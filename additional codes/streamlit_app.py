#!/usr/bin/env python
"""The PACKMAN Streamlit Web Application.

This is a modern web interface for PACKMAN functionality using Streamlit.

Features:
    * Hinge Prediction with ScanAlpha
    * hdANM molecular dynamics
    * Voronoi Packing Entropy calculation
    * Interactive 3D protein visualization

Authors:
    * Pranav Khade (https://github.com/Pranavkhade)
"""

import streamlit as st
import altair as alt
import hashlib
import numpy as np
import os
import tempfile
import logging
from pathlib import Path
import pandas as pd

# PACKMAN imports
from packman import molecule
from packman.apps import predict_hinge
from packman.anm import hdANM
from packman.entropy import PackingEntropy

# For visualization
import py3Dmol
import stmol

# Set page config
st.set_page_config(
    page_title="PACKMAN Web Interface",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Configure logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


# Global variables
hinge_colors = ['red', 'orange', 'yellow', 'green', 'blue', 'purple', 'cyan', 'magenta']
standard_amino_acids = (
    ("ALA", "Alanine"),
    ("ARG", "Arginine"),
    ("ASN", "Asparagine"),
    ("ASP", "Aspartic acid"),
    ("CYS", "Cysteine"),
    ("GLN", "Glutamine"),
    ("GLU", "Glutamic acid"),
    ("GLY", "Glycine"),
    ("HIS", "Histidine"),
    ("ILE", "Isoleucine"),
    ("LEU", "Leucine"),
    ("LYS", "Lysine"),
    ("MET", "Methionine"),
    ("PHE", "Phenylalanine"),
    ("PRO", "Proline"),
    ("SER", "Serine"),
    ("THR", "Threonine"),
    ("TRP", "Tryptophan"),
    ("TYR", "Tyrosine"),
    ("VAL", "Valine"),
)

# Get PACKMAN version
def get_version():
    """Get PACKMAN version"""
    try:
        import packman
        return packman.__version__
    except ImportError:
        return "Unknown"


def clear_session_keys(keys):
    for key in keys:
        value = st.session_state.pop(key, None)
        if isinstance(value, dict):
            temporary_directory = value.get("temporary_directory")
            if temporary_directory is not None:
                temporary_directory.cleanup()
        elif callable(getattr(value, "cleanup", None)):
            value.cleanup()


def clear_upload_cache_if_present(cache_key, invalidated_keys=()):
    if cache_key in st.session_state:
        clear_session_keys((cache_key, *invalidated_keys))


def save_uploaded_file(uploaded_file, cache_key, invalidated_keys=()):
    if uploaded_file is None:
        clear_upload_cache_if_present(cache_key, invalidated_keys)
        return None

    content = uploaded_file.getvalue()
    digest = hashlib.sha256(content).hexdigest()
    filename = Path(uploaded_file.name).name
    cached = st.session_state.get(cache_key)
    if (
        cached is not None
        and cached["digest"] == digest
        and cached["filename"] == filename
        and Path(cached["path"]).is_file()
    ):
        return cached["path"]

    clear_session_keys((cache_key, *invalidated_keys))
    temporary_directory = tempfile.TemporaryDirectory(prefix="packman_upload_")
    if not filename:
        temporary_directory.cleanup()
        raise ValueError("The uploaded file must have a filename.")

    file_path = Path(temporary_directory.name) / filename
    file_path.write_bytes(content)
    st.session_state[cache_key] = {
        "digest": digest,
        "filename": filename,
        "path": str(file_path),
        "temporary_directory": temporary_directory,
    }
    return str(file_path)


def invalidate_results_on_input_change(signature_key, signature, result_keys):
    previous_signature = st.session_state.get(signature_key)
    if previous_signature != signature:
        clear_session_keys(result_keys)
    st.session_state[signature_key] = signature


def download_structure_to_session(pdb_id, cache_key):
    normalized_id = pdb_id.strip().upper()
    if not normalized_id or not normalized_id.isalnum():
        raise ValueError("Enter a valid alphanumeric PDB ID.")

    cached = st.session_state.get(cache_key)
    if (
        cached is not None
        and cached["pdb_id"] == normalized_id
        and Path(cached["path"]).is_file()
    ):
        return cached["path"]

    clear_session_keys((cache_key,))
    temporary_directory = tempfile.TemporaryDirectory(prefix="packman_structure_")
    save_path = Path(temporary_directory.name) / (normalized_id + ".cif")
    try:
        molecule.download_structure(
            normalized_id,
            save_name=str(save_path.with_suffix("")),
            ftype="cif",
        )
        if not save_path.is_file():
            raise FileNotFoundError("The structure download did not create a CIF file.")
    except Exception:
        temporary_directory.cleanup()
        raise

    st.session_state[cache_key] = {
        "pdb_id": normalized_id,
        "path": str(save_path),
        "temporary_directory": temporary_directory,
    }
    return str(save_path)


def get_session_temporary_directory(cache_key):
    temporary_directory = st.session_state.get(cache_key)
    if (
        temporary_directory is None
        or not Path(temporary_directory.name).is_dir()
    ):
        clear_session_keys((cache_key,))
        temporary_directory = tempfile.TemporaryDirectory(
            prefix="packman_session_"
        )
        st.session_state[cache_key] = temporary_directory
    return Path(temporary_directory.name)


def load_structure_input(input_type, source_path, download_cache_key):
    """Load an uploaded structure or fetch a structure by PDB ID."""
    if not source_path:
        raise ValueError("Upload a structure file or enter a PDB ID.")

    if input_type == "PDB ID":
        pdb_id = source_path.strip()
        if Path(pdb_id).suffix.lower() in (".cif", ".pdb"):
            pdb_id = Path(pdb_id).stem
        source_path = download_structure_to_session(pdb_id, download_cache_key)

    file_type = Path(source_path).suffix.lstrip(".").lower()
    if file_type not in ("pdb", "cif"):
        raise ValueError("Structure files must have a .pdb or .cif extension.")

    structure = molecule.load_structure(source_path, ftype=file_type)
    if structure is None:
        raise ValueError(f"Could not load structure: {source_path}")
    return structure, source_path


# Custom CSS
st.markdown("""
    <style>
    .main {
        padding: 0rem 0rem;
    }
    .stTabs [data-baseweb="tab-list"] button [data-testid="stMarkdownContainer"] p {
        font-size: 1.25rem;
    }
    </style>
    """, unsafe_allow_html=True)

def render_protein_with_hinges(pdb_path, hinge_residues, chain_id=None):
    """Render protein structure with highlighted hinges"""
    
    if( os.path.splitext(pdb_path)[-1] == '' ):
        pdb_path = pdb_path + '.cif'
    else:
        pdb_path = pdb_path
        

    extension = os.path.splitext(pdb_path)[1].lower()

    if extension not in ['.pdb', '.cif']:
        st.error("Unsupported file format for visualization. Please use PDB or CIF files.")
        return
    
    try:
        if extension == '.pdb':
            view = py3Dmol.view(width=800, height=600)
            with open(pdb_path, 'r') as f:
                pdb_content = f.read()
            view.addModel(pdb_content, 'pdb')
        else:
            view = py3Dmol.view(width=800, height=600)
            with open(pdb_path, 'r') as f:
                pdb_content = f.read()
            view.addModel(pdb_content, 'cif')
        
        # Color protein white
        view.setStyle({'ss': 'h'}, {'cartoon': {'color': 'white'}})
        view.setStyle({'ss': 's'}, {'cartoon': {'color': 'white'}})
        view.setStyle({'ss': 'c'}, {'cartoon': {'color': 'white'}})
        
        # Color hinges
        for idx, (start, end) in enumerate(hinge_residues):
            color = hinge_colors[idx % len(hinge_colors)]
            for res_id in range(start, end + 1):
                if chain_id:
                    view.setStyle({'chain': chain_id, 'resi': res_id}, {'cartoon': {'color': color}})
                else:
                    view.setStyle({'resi': res_id}, {'cartoon': {'color': color}})
        
        view.zoomTo()
        stmol.showmol(view, height=600, width=800)
        
    except Exception as e:
        logger.exception("Could not render structure")
        st.error(f"Error rendering structure: {str(e)}")

def render_generated_movie(cif_file):
    """Render generated movie from hdANM"""
    try:
        mol = molecule.load_cif(cif_file)
        if mol is None:
            raise ValueError(f"Could not load generated movie: {cif_file}")

        all_models = ""
        with tempfile.TemporaryDirectory(prefix="packman_movie_frames_") as frame_directory:
            models = next(mol.get_models())
            for frame_number, model in enumerate(models):
                frame = molecule.Protein(str(frame_number), [model])
                frame_path = Path(frame_directory) / f"frame_{frame_number}.pdb"
                frame.write_pdb(str(frame_path))
                with open(frame_path, "r") as frame_file:
                    frame_content = frame_file.read()
                frame_content = frame_content.replace(
                    "Model\t0\n",
                    f"MODEL {frame_number}\n",
                )
                all_models += frame_content
            all_models += "END\n"

        view = py3Dmol.view(width=800, height=600)
        view.addModelsAsFrames(all_models, 'pdb')
        view.setStyle({}, {'cartoon': {'color': 'spectrum'}})
        view.zoomTo()
        view.animate({'loop': 'forward', 'interval': 50})
        stmol.showmol(view, height=600, width=800)

    except Exception as e:
        logger.exception("Could not render generated movie")
        st.error(f"Error rendering movie: {str(e)}")


def scan_alpha_hinge_prediction(backbone_atoms, alpha_start, alpha_stop, step_size):
    """
    Scan alpha values for hinge prediction.
    Uses the ScanAlpha algorithm to identify robust hinges.
    """
    if not backbone_atoms:
        raise ValueError("No backbone atoms were found for the selected chain.")
    if alpha_start >= alpha_stop:
        raise ValueError("Alpha End must be greater than Alpha Start.")
    if step_size <= 0:
        raise ValueError("Alpha Step must be greater than zero.")

    chain_id = backbone_atoms[0].get_parent().get_parent().get_id()
    
    # Scan through alpha values
    for alpha_val in np.arange(alpha_start, alpha_stop, step_size):
        alpha_val = np.around(alpha_val, decimals=1)
        with open(os.devnull, "w") as output_file:
            try:
                predict_hinge(backbone_atoms, Alpha=alpha_val, outputfile=output_file)
            except Exception:
                logger.debug(
                    "Hinge prediction failed for chain %s at alpha %.1f",
                    chain_id,
                    alpha_val,
                    exc_info=True,
                )
    
    hinges = backbone_atoms[0].get_parent().get_parent().get_hinges()
    
    # Remove insignificant hinges with p-value < 0.05
    pre_overlap = []
    for i in range(0, len(hinges)):
        for j in range(i + 1, len(hinges)):
            h1 = [k.get_id() for k in hinges[i].get_elements()]
            h2 = [k.get_id() for k in hinges[j].get_elements()]
            if (hinges[i].get_pvalue() <= 0.05 and 
                hinges[j].get_pvalue() <= 0.05 and 
                len(set(h1).intersection(h2)) > 0):
                hinge_union = list(set(h1).union(h2))
                
                flag = True
                for k in range(0, len(pre_overlap)):
                    if len(set(pre_overlap[k]).intersection(hinge_union)) > 0:
                        pre_overlap[k] = list(set(pre_overlap[k]).union(hinge_union))
                        flag = False
                        break
                
                if flag:
                    pre_overlap.append(hinge_union)
    
    # Merge overlapping hinges
    overlap = []
    for i in range(0, len(pre_overlap)):
        flag = True
        for j in range(0, len(overlap)):
            if len(set(overlap[j]).intersection(pre_overlap[i])) > 0:
                overlap[j] = list(set(overlap[j]).union(pre_overlap[i]))
                flag = False
        
        if flag:
            overlap.append(pre_overlap[i])
    
    # Filter to remove hinges at the end (within 3 residues)
    max_minus_3 = max([i.get_parent().get_id() for i in backbone_atoms]) - 3
    
    # Sort and filter
    overlap = sorted(overlap, key=lambda x: x[0])
    overlap = [sorted(i) for i in overlap if max_minus_3 not in i]
    
    return overlap, hinges

def page_home():
    """Home page"""
    st.title("🧬 PACKMAN Web Interface")
    st.write(f"**Version:** {get_version()}")
    
    col1, col2 = st.columns(2)
    
    with col1:
        st.header("About PACKMAN")
        st.write("""
        PACKMAN (Protein pACKing and Motion ANalysis) is a multi-utility tool 
        for studying protein packing and its effects on protein dynamics.
        
        ### Key Features:
        - 🔍 **Hinge Prediction**: Identify flexible protein hinges (domains)
        - 📊 **hdANM Analysis**: Elastic Network Model for dynamics
        - 📈 **Packing Entropy**: Voronoi-based entropy calculations
        """)
    
    with col2:
        st.header("Quick Links")
        st.markdown("""
        - 📚 [Documentation](https://py-packman.readthedocs.io/)
        - 🐙 [GitHub Repository](https://github.com/Pranavkhade/PACKMAN)
        """)
    
    st.divider()
    st.info("""
    **Getting Started:** Select a tool from the sidebar to begin your analysis.
    You can upload PDB files or use PDB IDs to fetch structures automatically.
    """)

def page_hinge_prediction():
    """Hinge Prediction page with ScanAlpha"""
    st.title("🔍 Hinge Prediction (ScanAlpha)")
    
    st.write("""
    This tool identifies protein hinges (flexible regions separating domains) 
    using an enhanced alpha scanning algorithm.
    """)
    
    col1, col2 = st.columns([2, 1])
    hinge_result_keys = (
        "hinge_results",
        "hinge_residues",
        "hinge_pdb_path",
        "hinge_chain_lengths",
    )
    
    with col1:
        st.subheader("Input Settings")
        
        # File upload or PDB ID
        input_type = st.radio(
            "Select input method:",
            ["Upload PDB", "PDB ID"],
            key="hinge_input",
        )
        
        if input_type == "Upload PDB":
            clear_session_keys(("hinge_structure_download",))
            uploaded_file = st.file_uploader(
                "Choose a PDB/CIF file",
                type=["pdb", "cif"],
                key="hinge_file",
            )
            pdb_path = save_uploaded_file(
                uploaded_file,
                "hinge_structure_upload",
                hinge_result_keys,
            )
        else:
            clear_upload_cache_if_present(
                "hinge_structure_upload",
                hinge_result_keys,
            )
            pdb_id = st.text_input(
                "Enter PDB ID (e.g., 1EXR):",
                value="1EXR",
                key="hinge_pdb_id",
            )
            pdb_path = pdb_id
        
    
    with col2:
        st.subheader("Alpha Scan Parameters")
        alpha_start = st.number_input("Alpha Start:", min_value=0.0, max_value=1000.0, value=2.8, step=0.1)
        alpha_end = st.number_input("Alpha End:", min_value=0.0, max_value=10000.0, value=5.0, step=0.1)
        alpha_step = st.number_input("Alpha Step:", min_value=0.01, max_value=1.0, value=0.5, step=0.1)
    
    chain_id = st.text_input("Chain ID (leave empty for all chains):", value="")
    invalidate_results_on_input_change(
        "hinge_input_signature",
        (input_type, pdb_path, chain_id, alpha_start, alpha_end, alpha_step),
        hinge_result_keys,
    )
    
    if st.button("Run Hinge Prediction", type="primary", width="stretch"):
        clear_session_keys(hinge_result_keys)
        try:
            if alpha_start >= alpha_end:
                raise ValueError("Alpha End must be greater than Alpha Start.")
            if alpha_step <= 0:
                raise ValueError("Alpha Step must be greater than zero.")
            with st.spinner("Loading structure..."):
                mol, pdb_path = load_structure_input(
                    input_type,
                    pdb_path,
                    "hinge_structure_download",
                )
            
            st.success("Structure loaded successfully!")
            
            # Get all hinges data
            all_hinges_data = []
            hinge_residues = []
            
            if chain_id:
                try:
                    backbone = [j for i in mol[0][chain_id].get_backbone() for j in i if j is not None]
                    overlap, hinges = scan_alpha_hinge_prediction(backbone, alpha_start, alpha_end, alpha_step)
                    
                    for idx, hinge_res in enumerate(overlap):
                        hinge_hinges = [h for h in hinges if 
                                       hinge_res[0] in [r.get_id() for r in h.get_elements()]]
                        p_value = hinge_hinges[0].get_pvalue() if hinge_hinges else "N/A"
                        all_hinges_data.append({
                            'ID': idx + 1,
                            'Chain': chain_id,
                            'Start': hinge_res[0],
                            'End': hinge_res[-1],
                            'P-value': p_value,
                            'color': hinge_colors[idx % len(hinge_colors)]
                        })
                        hinge_residues.append((hinge_res[0], hinge_res[-1]))
                except Exception as e:
                    st.error(f"Error processing chain {chain_id}: {str(e)}")
                    logger.exception("Hinge prediction failed for chain %s", chain_id)
                    return
            else:
                st.info("Processing all chains...")
                for ch in mol[0].get_chains():
                    try:
                        backbone = [j for i in mol[0][ch.get_id()].get_backbone() for j in i if j is not None]
                        overlap, hinges = scan_alpha_hinge_prediction(backbone, alpha_start, alpha_end, alpha_step)
                        
                        for idx, hinge_res in enumerate(overlap):
                            hinge_hinges = [h for h in hinges if 
                                           hinge_res[0] in [r.get_id() for r in h.get_elements()]]
                            p_value = hinge_hinges[0].get_pvalue() if hinge_hinges else "N/A"
                            all_hinges_data.append({
                                'ID': len(all_hinges_data) + 1,
                                'Chain': ch.get_id(),
                                'Start': hinge_res[0],
                                'End': hinge_res[-1],
                                'P-value': p_value,
                                'color': hinge_colors[len(all_hinges_data) % len(hinge_colors)]
                            })
                            hinge_residues.append((hinge_res[0], hinge_res[-1]))
                    except Exception as e:
                        logger.warning(
                            "Skipping chain %s after hinge prediction error: %s",
                            ch.get_id(),
                            e,
                            exc_info=True,
                        )
                        st.warning(f"Could not process chain {ch.get_id()}: {e}")
                        continue

            chain_lengths = {}
            for chain in mol[0].get_chains():
                residue_ids = [residue.get_id() for residue in chain.get_residues()]
                if residue_ids:
                    chain_lengths[chain.get_id()] = max(residue_ids)

            # Display results and save to session state
            if all_hinges_data:
                st.success(f"Found {len(all_hinges_data)} hinge(s)!")
                
                # Save to session state
                st.session_state['hinge_results'] = all_hinges_data
                st.session_state['hinge_residues'] = hinge_residues
                st.session_state['hinge_pdb_path'] = pdb_path
                st.session_state['hinge_chain_lengths'] = chain_lengths
            else:
                st.warning("No hinges detected with the given parameters. Try adjusting the alpha values.")
        
        except ValueError as e:
            st.error(f"Invalid hinge prediction input: {e}")
            logger.warning("Invalid hinge prediction input: %s", e)
        except Exception as e:
            st.error(f"Error during analysis: {str(e)}")
            logger.exception("Hinge prediction error")

    # Display results from session state (persists across reruns)
    if 'hinge_results' in st.session_state and st.session_state['hinge_results']:
        all_hinges_data = st.session_state['hinge_results']
        hinge_residues = st.session_state['hinge_residues']
        pdb_path = st.session_state['hinge_pdb_path']
        
        # Display table
        st.subheader("Detected Hinges")
        st.dataframe(all_hinges_data, width="stretch")

        # Visualization
        st.subheader("3D Structure Visualization")

        try:
            render_protein_with_hinges(pdb_path, hinge_residues, chain_id if chain_id else None)
        except Exception as e:
            st.warning(f"Could not render 3D visualization: {str(e)}")
        
        # Download results
        st.subheader("Download .HNG file. (Necessary for hdANM hinge-based analysis)")
        
        # Select hinge numbers to download in .hng file
        selected_hinge_ids = st.multiselect("Select hinges to download:", [h['ID'] for h in all_hinges_data], key="hinge_ids")

        chain_lengths = st.session_state.get("hinge_chain_lengths", {})
        hng_content = generate_hng_file(
            pdb_path,
            all_hinges_data,
            selected_hinge_ids,
            chain_lengths,
        )
        st.download_button(
            label="Download .HNG file",
            data=hng_content,
            file_name=f"{Path(pdb_path).stem}.hng",
            mime="text/plain"
        )

def generate_hng_file(pdb_path, hinges_data, selected_ids, chain_lengths):
    """Generate .hng format file"""
    filename = Path(pdb_path).stem
    content = []

    # Filter hinges that are selected
    selected_hinges = [h for h in hinges_data if h['ID'] in selected_ids]

    st.info("Note: At least 3 residues are needed in each domain. Beware of hinges on the beginning and end of protein chains.")
    
    # remove hinges that are not selected and add domain information based on hinge positions

    #
    
    prev_end = 0
    domain_count = 1
    for i, hinge in enumerate(selected_hinges):
        chain = hinge['Chain']
        start = hinge['Start']
        end = hinge['End']
        
        # add domain information
        if i == 0:
            content.append(f"{filename}_{chain}\tD{domain_count}\t1:{start - 1}")
            domain_count += 1
        elif hinge['Chain'] != selected_hinges[i-1]['Chain']:
            content.append(f"{filename}_{chain}\tD{domain_count}\t1:{start - 1}")
            domain_count += 1
        else:
            # start from previous hinge end + 1
            content.append(f"{filename}_{chain}\tD{domain_count}\t{prev_end + 1}:{start - 1}")
            domain_count += 1

        content.append(f"{filename}_{chain}\tH{hinge['ID']}\t{start}:{end}")

        # add domain information if another hinge doesnt exist in the given chain
        next_chain = selected_hinges[i + 1]['Chain'] if i + 1 < len(selected_hinges) else None
        if next_chain != chain:
            content.append(f"{filename}_{chain}\tD{domain_count}\t{end + 1}:{chain_lengths[chain]}")
            domain_count += 1
            # display warning if less than 3 residues in the last domain
            if chain_lengths[chain] - end < 3:
                st.warning(f"Warning: Last domain in chain {chain} has less than 3 residues, which may affect hdANM analysis.")
        
        prev_end = end
        
    return "\n".join(content)


def page_hdanm():
    """hdANM Analysis page"""
    st.title("📊 hdANM Analysis")
    
    st.write("""
    hdANM (Hinge-Domain Anisotropic Network Model) is a comprehensive 
    elastic network model for protein dynamics analysis. This tool generates 
    all modes of motion for your protein structure.
    """)
    
    col1, col2 = st.columns([2, 1])
    hdanm_result_keys = (
        "hdanm_model",
        "hdanm_eigenvalues",
        "hdanm_eigenvectors",
        "hdanm_fluctuations",
        "hdanm_movie_generated",
        "hdanm_movie_file",
        "hdanm_movie_content",
        "hdanm_movie_directory",
        "hdanm_source_path",
    )
    
    with col1:
        st.subheader("Input Settings")
        
        # File upload or PDB ID
        input_type = st.radio("Select input method:", ["Upload PDB", "PDB ID"], key="hdanm_input")
        pdb_path = None
        hng_path = None
        
        if input_type == "Upload PDB":
            clear_session_keys(("hdanm_structure_download",))
            uploaded_file = st.file_uploader("Choose a PDB/CIF file", type=["pdb", "cif"], key="hdanm_file")
            pdb_path = save_uploaded_file(
                uploaded_file,
                "hdanm_structure_upload",
                hdanm_result_keys,
            )
        else:
            clear_upload_cache_if_present(
                "hdanm_structure_upload",
                hdanm_result_keys,
            )
            pdb_id = st.text_input("Enter PDB ID (e.g., 1EXR):", value="1EXR", key="hdanm_pdb_id")
            pdb_path = pdb_id
        
        uploaded_hng_file = st.file_uploader("Upload .HNG file for hinge-based analysis", type=["hng"], key="hdanm_hng_file")
        hng_path = save_uploaded_file(
            uploaded_hng_file,
            "hdanm_hng_upload",
            hdanm_result_keys,
        )


    
    with col2:
        st.subheader("ANM Parameters")
        cutoff = st.number_input("Cutoff Distance (Å):", min_value=1.0, max_value=30.0, value=15.0)
        power = st.number_input("Power of Distance:", min_value=-5, max_value=5, value=0)
        mass_type = st.selectbox("Mass Type:", ["Molecular Weight", "Unit", "Atomics Mass"])
    
    chain_id = st.text_input("Chain ID (leave empty for all):", value="", key="hdanm_chain")
    hdanm_signature = (
        input_type,
        pdb_path,
        hng_path,
        chain_id,
        cutoff,
        power,
        mass_type,
    )
    invalidate_results_on_input_change(
        "hdanm_input_signature",
        hdanm_signature,
        hdanm_result_keys,
    )
    
    if st.button("Run hdANM Analysis", type="primary", width="stretch"):
        clear_session_keys(hdanm_result_keys)
        try:
            if not hng_path or not Path(hng_path).is_file():
                raise ValueError("Upload an HNG file before running hdANM.")
            with st.spinner("Loading structure..."):
                mol, pdb_path = load_structure_input(
                    input_type,
                    pdb_path,
                    "hdanm_structure_download",
                )
            
            st.success("Structure loaded!")
            
            # Get C-alpha atoms
            calpha = []
            if chain_id:
                try:
                    calpha = [i for i in mol[0][chain_id].get_calpha() if i is not None]
                except Exception as e:
                    st.error(f"Error processing chain {chain_id}: {str(e)}")
                    return
            else:
                for chain in mol[0].get_chains():
                    calpha.extend([i for i in mol[0][chain.get_id()].get_calpha() if i is not None])
            
            if not calpha:
                st.error("No C-alpha atoms found!")
                return
            
            with st.spinner("Computing hdANM..."):
                # Run hdANM
                Model = hdANM(calpha, hng_path, dr=cutoff, power=power)
                
                mass_map = {
                    "Molecular Weight": "residue",
                    "Unit": "unit",
                    "Atomics Mass": "atom"
                }
                Model.calculate_hessian(mass_type=mass_map[mass_type])
                Model.calculate_decomposition()
                
            
            st.success("Analysis complete!")
            
            Model.calculate_fluctuations()
            st.session_state['hdanm_model'] = Model
            st.session_state['hdanm_eigenvalues'] = Model.get_eigenvalues()
            st.session_state['hdanm_eigenvectors'] = Model.get_RT_eigen_vectors()
            st.session_state['hdanm_fluctuations'] = Model.get_fluctuations()
            st.session_state['hdanm_source_path'] = pdb_path
        except ValueError as e:
            st.error(f"Invalid hdANM input: {e}")
            logger.warning("Invalid hdANM input: %s", e)
        except Exception as e:
            st.error(f"Error during hdANM analysis: {str(e)}")
            logger.exception("hdANM error")

    if 'hdanm_model' in st.session_state:
        if st.session_state.get('hdanm_eigenvectors') is None:
            st.session_state['hdanm_eigenvectors'] = st.session_state['hdanm_model'].get_RT_eigen_vectors()

        # Display eigenvalues
        st.subheader("Eigenvalue Spectrum")
        eigenvalues = st.session_state['hdanm_eigenvalues']
        eigenvalues_sorted = sorted(eigenvalues)[:50]  # Show first 50
        # get the real part
        eigenvalues_sorted = [ev.real for ev in eigenvalues_sorted]
        
        col1, col2, col3 = st.columns(3)
        with col1:
            st.line_chart(eigenvalues_sorted)
        with col2:
            st.metric("Number of Modes", len(eigenvalues))
            st.metric("First Non-rigid Mode", "6" if len(eigenvalues) >= 6 else len(eigenvalues))
        with col3:
            fluctuations = np.asarray(
                st.session_state["hdanm_fluctuations"]
            ).real
            max_fluctuation = (
                np.max(fluctuations) if fluctuations.size else 0
            )
            if np.isfinite(max_fluctuation) and max_fluctuation > 0:
                normalized_fluctuations = fluctuations / max_fluctuation
                st.line_chart(normalized_fluctuations)
            else:
                st.info("Fluctuations are zero; no normalized profile is available.")

        # Download options
        st.subheader("Download Results")
        col1, col2 = st.columns(2)
        
        with col1:
            twod_array = list(st.session_state['hdanm_eigenvectors'])

            #2d array to csv string
            full_eigenvectors_csv = ""
            for row in twod_array:
                full_eigenvectors_csv += ",".join([str(val.real) for val in row]) + "\n"
            

            st.download_button(
                label="Download Eigenvectors (CSV)",
                data=full_eigenvectors_csv,
                file_name="eigenvectors.csv",
                mime="text/csv"
            )
        
        with col2:
            eigenvalues_csv = np.array2string(st.session_state['hdanm_eigenvalues'], separator=',')
            st.download_button(
                label="Download Eigenvalues (CSV)",
                data=eigenvalues_csv,
                file_name="eigenvalues.csv",
                mime="text/csv"
            )
        
        # Movie generation
        st.subheader("Generate Motion Movies")
        
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            mode_num = st.number_input("Mode Number:", min_value=6, max_value=len(eigenvalues), value=6)
        with col2:
            n_frames = st.number_input("Number of Frames:", min_value=5, max_value=50, value=10)
            st.session_state['hdanm_n_frames'] = n_frames
        with col3:
            scale = st.number_input("Movie Scale:", min_value=0.1, max_value=100.0, value=10.0)
        with col4:
            projection = st.selectbox("Projection Method:", ["Curvilinear", "Linear"])
        
        ca_to_aa = st.checkbox("Project C-Alpha motions to all atoms", value=True)

        if(ca_to_aa is False):
            st.warning("Movie will not appear if the all atoms are not projected. Please download and visualize .cif file locally.")
        
        movie_signature = (mode_num, n_frames, scale, projection, ca_to_aa)
        invalidate_results_on_input_change(
            "hdanm_movie_signature",
            movie_signature,
            (
                "hdanm_movie_generated",
                "hdanm_movie_file",
                "hdanm_movie_content",
            ),
        )

        if st.button("Generate Movie"):
            st.session_state['hdanm_movie_generated'] = False
            try:
                with st.spinner("Generating movie..."):
                    projection_map = {"Curvilinear": "curvilinear", "Linear": "linear"}
                    movie_directory = get_session_temporary_directory(
                        "hdanm_movie_directory"
                    )
                    movie_path = movie_directory / f"mode_{int(mode_num)}.cif"
                    st.session_state['hdanm_model'].calculate_movie(
                        mode_num,
                        n=n_frames,
                        scale=scale,
                        extrapolation=projection_map[projection],
                        ca_to_aa=ca_to_aa,
                        output_filename=str(movie_path),
                    )
                
                st.success(f"Movie generated for mode {mode_num}!")

                st.session_state['hdanm_movie_file'] = str(movie_path)
                st.session_state['hdanm_movie_generated'] = True
            except Exception as e:
                st.error(f"Error generating movie: {str(e)}")
                logger.exception("hdANM movie generation failed")

        if 'hdanm_movie_generated' in st.session_state and st.session_state['hdanm_movie_generated']:
                st.subheader("3D Structure Visualization")

                try:
                    # render the generated movie inside a box
                    render_generated_movie(st.session_state['hdanm_movie_file'])
                except Exception as e:
                    st.warning(f"Could not render 3D visualization: {str(e)}")
                
                if os.path.exists(st.session_state['hdanm_movie_file']):
                    with open(st.session_state['hdanm_movie_file'], 'r') as f:
                        movie_content = f.read()
                        st.session_state['hdanm_movie_content'] = movie_content
                    st.download_button(
                        label="Download Movie (CIF)",
                        data=st.session_state['hdanm_movie_content'],
                        file_name=Path(st.session_state['hdanm_movie_file']).name,
                        mime="text/plain"
                    )

def render_packing_entropy_results(
    results,
    probe_size,
    onsphere_points,
    source_name="packing_entropy",
):
    if not results:
        st.warning("No results obtained. Check your parameters.")
        return

    st.subheader("Packing Entropy Results")
    st.dataframe(results, width="stretch")

    results_df = pd.DataFrame(results)
    safe_source_name = "".join(
        character
        for character in str(source_name)
        if character.isalnum() or character in ("-", "_")
    ) or "packing_entropy"
    st.download_button(
        "Download results (CSV)",
        data=results_df.to_csv(index=False).encode("utf-8"),
        file_name=f"{safe_source_name}_packing_entropy.csv",
        mime="text/csv",
    )
    results_df["Packing_Entropy"] = pd.to_numeric(
        results_df["Packing_Entropy"],
        errors="coerce",
    )
    residue_df = results_df[
        results_df["Residue_ID"].notna()
        & results_df["Packing_Entropy"].notna()
        & np.isfinite(results_df["Packing_Entropy"])
        & ~results_df["Chain"].isin(["TOTAL", "NORMALIZED"])
    ].copy()
    residue_df["Residue_ID"] = pd.to_numeric(
        residue_df["Residue_ID"],
        errors="coerce",
    )
    residue_df = residue_df.dropna(subset=["Residue_ID"])

    if residue_df.empty:
        st.warning("No residue-level entropy values are available to plot.")
        return

    frame_options = sorted(residue_df["Frame"].dropna().unique().tolist(), key=str)
    selected_frame = st.selectbox(
        "Frame for residue plots",
        frame_options,
        key="entropy_plot_frame",
    )
    frame_data = residue_df[residue_df["Frame"] == selected_frame].copy()
    frame_summary = results_df[results_df["Frame"] == selected_frame]
    total_entropy = frame_summary.loc[
        frame_summary["Chain"] == "TOTAL",
        "Packing_Entropy",
    ]
    normalized_entropy = frame_summary.loc[
        frame_summary["Chain"] == "NORMALIZED",
        "Packing_Entropy",
    ]

    metric_cols = st.columns(3)
    metric_cols[0].metric(
        "Total packing entropy",
        f"{total_entropy.iloc[0]:.2f}" if not total_entropy.empty else "N/A",
    )
    metric_cols[1].metric(
        "Normalized entropy (3N-6)",
        f"{normalized_entropy.iloc[0]:.4f}" if not normalized_entropy.empty else "N/A",
    )
    metric_cols[2].metric("Residues plotted", len(frame_data))
    st.caption(
        f"Probe radius: {probe_size:.1f} Å · "
        f"Surface points per atom: {onsphere_points}"
    )

    profile_col, distribution_col = st.columns(2)
    with profile_col:
        st.markdown("#### Residue entropy profile")
        profile = alt.Chart(frame_data).mark_line(point=True).encode(
            x=alt.X("Residue_ID:Q", title="Residue ID"),
            y=alt.Y("Packing_Entropy:Q", title="Packing entropy"),
            color=alt.Color("Chain:N", title="Chain"),
            tooltip=[
                alt.Tooltip("Chain:N"),
                alt.Tooltip("Residue_Name:N", title="Residue"),
                alt.Tooltip("Residue_ID:Q", title="Residue ID"),
                alt.Tooltip("Packing_Entropy:Q", format=".3f"),
            ],
        ).interactive()
        st.altair_chart(profile, width="stretch")

    with distribution_col:
        st.markdown("#### Entropy distribution by chain")
        distribution = alt.Chart(frame_data).mark_boxplot(
            extent="min-max",
        ).encode(
            x=alt.X("Chain:N", title="Chain"),
            y=alt.Y("Packing_Entropy:Q", title="Packing entropy"),
            color=alt.Color("Chain:N", legend=None),
        )
        st.altair_chart(distribution, width="stretch")

    st.markdown("#### Highest-entropy residues")
    with st.expander("Exclude amino acids from this plot"):
        exclusion_columns = st.columns(4)
        excluded_amino_acids = {
            code
            for index, (code, name) in enumerate(standard_amino_acids)
            if exclusion_columns[index % len(exclusion_columns)].checkbox(
                "{} - {}".format(code, name),
                key="packing_entropy_exclude_{}".format(code),
            )
        }

    eligible_residues = frame_data[
        ~frame_data["Residue_Name"].str.upper().isin(excluded_amino_acids)
    ]
    top_residues = eligible_residues.nlargest(15, "Packing_Entropy").copy()
    if top_residues.empty:
        st.info("No residues remain in the plot after applying the exclusions.")
    else:
        top_residues["Residue"] = top_residues.apply(
            lambda row: "{}:{}{}".format(
                row["Chain"],
                row["Residue_Name"],
                int(row["Residue_ID"]),
            ),
            axis=1,
        )
        top_chart = alt.Chart(top_residues).mark_bar().encode(
            x=alt.X("Packing_Entropy:Q", title="Packing entropy"),
            y=alt.Y(
                "Residue:N",
                sort=top_residues["Residue"].tolist(),
                title="Chain: residue",
            ),
            color=alt.Color("Chain:N", title="Chain"),
            tooltip=[
                alt.Tooltip("Residue:N"),
                alt.Tooltip("Packing_Entropy:Q", format=".3f"),
            ],
        )
        st.altair_chart(top_chart, width="stretch")

    if residue_df["Frame"].nunique() > 1:
        st.markdown("#### Packing entropy across frames")
        heatmap = alt.Chart(residue_df).mark_rect().encode(
            x=alt.X("Residue_ID:O", title="Residue ID"),
            y=alt.Y("Frame:O", title="Frame"),
            color=alt.Color(
                "Packing_Entropy:Q",
                title="Packing entropy",
                scale=alt.Scale(scheme="viridis"),
            ),
            tooltip=[
                alt.Tooltip("Chain:N"),
                alt.Tooltip("Frame:O"),
                alt.Tooltip("Residue_Name:N", title="Residue"),
                alt.Tooltip("Residue_ID:Q", title="Residue ID"),
                alt.Tooltip("Packing_Entropy:Q", format=".3f"),
            ],
        ).properties(
            height=min(600, max(180, 24 * residue_df["Frame"].nunique())),
        ).facet(
            column=alt.Column("Chain:N", title="Chain"),
        )
        st.altair_chart(heatmap, width="stretch")


def page_packing_entropy():
    """Voronoi Packing Entropy page"""
    st.title("📈 Voronoi Packing Entropy")
    
    st.write("""
    Calculate packing entropy using Voronoi tessellation to analyze 
    how tightly atoms are packed in your protein structure.
    """)
    st.info("Please remove hydrogen atoms from your structure for accurate entropy calculations, as they can skew the results.")
    col1, col2 = st.columns([2, 1])
    
    with col1:
        st.subheader("Input Settings")
        
        # File upload or PDB ID
        input_type = st.radio("Select input method:", ["Upload PDB", "PDB ID"], key="entropy_input")
        pdb_path = None
        
        if input_type == "Upload PDB":
            clear_session_keys(("entropy_structure_download",))
            uploaded_file = st.file_uploader("Choose a PDB/CIF file", type=["pdb", "cif"], key="entropy_file")
            pdb_path = save_uploaded_file(
                uploaded_file,
                "entropy_structure_upload",
                (
                    "packing_entropy_results",
                    "packing_entropy_source_name",
                ),
            )
        else:
            clear_upload_cache_if_present(
                "entropy_structure_upload",
                (
                    "packing_entropy_results",
                    "packing_entropy_source_name",
                ),
            )
            pdb_id = st.text_input("Enter PDB ID (e.g., 1EXR):", value="1EXR", key="entropy_pdb_id")
            pdb_path = pdb_id
    
    with col2:
        st.subheader("Entropy Parameters")
        probe_size = st.number_input("Probe Size (Å):", min_value=0.1, max_value=5.0, value=1.4, step=0.1)
        onsphere_points = st.number_input("On-Sphere Points:", min_value=10, max_value=100, value=30, step=5)
    
    chain_ids_input = st.text_input("Chain IDs (comma-separated, leave empty for all):", value="")
    entropy_result_keys = (
        "packing_entropy_results",
        "packing_entropy_source_name",
        "packing_entropy_probe_size",
        "packing_entropy_onsphere_points",
    )
    invalidate_results_on_input_change(
        "packing_entropy_input_signature",
        (input_type, pdb_path, chain_ids_input, probe_size, onsphere_points),
        entropy_result_keys,
    )
    
    if st.button("Calculate Packing Entropy", type="primary", width="stretch"):
        clear_session_keys(entropy_result_keys)
        try:
            with st.spinner("Loading structure..."):
                mol, pdb_path = load_structure_input(
                    input_type,
                    pdb_path,
                    "entropy_structure_download",
                )
            
            st.success("Structure loaded!")
            
            # Parse chain IDs
            chains = None
            if chain_ids_input.strip():
                chains = [
                    chain.strip()
                    for chain in chain_ids_input.split(",")
                    if chain.strip()
                ]
                available_chains = {
                    chain.get_id() for chain in mol[0].get_chains()
                }
                unknown_chains = sorted(set(chains) - available_chains)
                if unknown_chains:
                    raise ValueError(
                        "Unknown chain ID(s): {}".format(", ".join(unknown_chains))
                    )
            
            with st.spinner("Computing packing entropy..."):
                results = []
                
                for frame in mol:
                    try:
                        frame_atoms = list(frame.get_atoms())
                        selected_atoms = [
                            atom
                            for atom in frame_atoms
                            if chains is None
                            or atom.get_parent().get_parent().get_id() in chains
                        ]
                        if len(selected_atoms) < 3:
                            raise ValueError(
                                "At least three atoms are required for entropy calculation."
                            )

                        result = PackingEntropy(
                            frame_atoms,
                            chains=chains,
                            probe_size=probe_size,
                            onspherepoints=onsphere_points
                        )
                        
                        for residue in frame.get_residues():
                            residue_chain = residue.get_parent().get_id()
                            if chains is not None and residue_chain not in chains:
                                continue
                            entropy = residue.get_entropy("PackingEntropy")
                            if entropy is not None and np.isfinite(entropy):
                                results.append({
                                    'Frame': frame.get_id(),
                                    'Chain': residue_chain,
                                    'Residue_ID': residue.get_id(),
                                    'Residue_Name': residue.get_name(),
                                    'Packing_Entropy': entropy
                                })
                        
                        # Add frame totals
                        results.append({
                            'Frame': frame.get_id(),
                            'Chain': 'TOTAL',
                            'Residue_ID': None,
                            'Residue_Name': 'Frame Total',
                            'Packing_Entropy': result.get_total_entropy()
                        })
                        
                        normalization_factor = 3 * len(selected_atoms) - 6
                        normalized = (
                            result.get_total_entropy() / normalization_factor
                        )
                        results.append({
                            'Frame': frame.get_id(),
                            'Chain': 'NORMALIZED',
                            'Residue_ID': None,
                            'Residue_Name': 'Normalized (3N-6)',
                            'Packing_Entropy': normalized
                        })
                    except Exception as e:
                        logger.warning(
                            "Packing entropy failed for frame %s: %s",
                            frame.get_id(),
                            e,
                            exc_info=True,
                        )
                        st.warning(f"Could not process frame {frame.get_id()}: {e}")
                        continue
            
            if not results:
                st.warning("No packing entropy results were produced.")
                return
            st.success("Calculation complete!")
            st.session_state["packing_entropy_results"] = results
            st.session_state["packing_entropy_probe_size"] = probe_size
            st.session_state["packing_entropy_onsphere_points"] = onsphere_points
            st.session_state["packing_entropy_source_name"] = Path(pdb_path).stem
        except ValueError as e:
            st.error(f"Invalid packing entropy input: {e}")
            logger.warning("Invalid packing entropy input: %s", e)
        except Exception as e:
            st.error(f"Error during calculation: {str(e)}")
            logger.exception("Packing entropy error")

    if "packing_entropy_results" in st.session_state:
        render_packing_entropy_results(
            st.session_state["packing_entropy_results"],
            st.session_state["packing_entropy_probe_size"],
            st.session_state["packing_entropy_onsphere_points"],
            st.session_state["packing_entropy_source_name"],
        )

def main():
    """Main application"""
    # Sidebar navigation
    with st.sidebar:
        st.markdown("# PACKMAN Tools")
        st.divider()
        
        page = st.radio(
            "Select Analysis:",
            [
                "🏠 Home",
                "🔍 Hinge Prediction",
                "📊 hdANM Analysis",
                "📈 Packing Entropy"
            ]
        )
        
        st.divider()
        st.markdown("### About")
        st.info(f"PACKMAN v{get_version()}")
        st.markdown("""
        [GitHub](https://github.com/Pranavkhade/PACKMAN) • 
        [Docs](https://py-packman.readthedocs.io/)""")
    
    # Route to pages
    if page == "🏠 Home":
        page_home()
    elif page == "🔍 Hinge Prediction":
        page_hinge_prediction()
    elif page == "📊 hdANM Analysis":
        page_hdanm()
    elif page == "📈 Packing Entropy":
        page_packing_entropy()

if __name__ == "__main__":
    main()
