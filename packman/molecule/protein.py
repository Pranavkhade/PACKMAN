# -*- coding: utf-8 -*-
"""The 'Protein' object host file.

This is file information, not the class information. This information is only for the API developers.
Please read the 'Protein' object documentation for details.

Citation:
    Pranav M Khade, Robert L Jernigan, PACKMAN-Molecule: Python Toolbox for Structural Bioinformatics, Bioinformatics Advances, 2022;, vbac007, https://doi.org/10.1093/bioadv/vbac007

Example::

    from packman.molecule import Protein
    help( Protein )

Authors:
    * Pranav Khade (https://github.com/Pranavkhade)
"""

from numpy import around

from typing import TYPE_CHECKING, List, Iterable, Union

if(TYPE_CHECKING):
    from . import Model

class Protein():
    """This class contains the information about the 'Protein' object (ref:`packman.molecule.Protein`).

    This class contains all the information available about the Protein and stores everything in itself. The Protein class is the highest in the hierarchy of the 'molecule' API classes.
    the order of hierarchy being: Protein> Model> Chain> Residue> Atom. This class is also the component of the 'molecule' module API.
    Please read the Tutorials and Documentation for more details.

    Note:
        * Please refer to the [https://web.archive.org/web/20080905024351/http://www.wwpdb.org/docs.html] for the description of the arguments.
    

    Args:
        id (int)                         : Protein ID
        name (str)                       : Protein Name
        Models ([packman.molecule.Model]): Protein models/frames of the structure. (NMR files usually have multiple conformers of the same protein)
    """
    
    def __init__(self, id: int, Models: List['Model']):
        self.__id = id
        self.__Models = Models
        self.__Data = None
    
    def __getitem__(self, ModelNumber: int) -> 'Model':
        return self.__Models[ModelNumber]
    
    def __repr__(self) -> str:
        return '<Protein from '+str(self.__id)+'>'

    #Get Functions
    def get_id(self) -> int:
        """Get the ID for the Protein object.

        Returns:
            int if successful, None otherwise.
        """
        return self.__id

    def get_models(self) -> Iterable['Model']:
        """Get all the models at once. Useful for the iterations.

        Returns:
            Generator of all the 'models' in the PDB file.
        """
        yield self.__Models

    def get_data(self):
        """Get the misc data (other than coordinates) from the file.

        Returns:
            Array of Strings
        """
        return self.__Data

    def get_sequence(self, all_models: bool= False):
        """Get the sequence of the protein.

        Args:
            all_models (bool, optional): Get sequence of the all frames; useless if sequence accross the models is identical. Defaults to False.

        Returns:
            Protein sequence in FASTA format.
        """
        for model_ in self:
            try:
                return model_.get_sequence()
            except Exception:
                None
            if(all_models is False):
                break

    #Set functions
    def set_data(self, data):
        """Set the misc data (other than coordiantes) to the Protein object.

        Args:
            data (array): Array of String 
        
        Note:
            * All the properties are planned to be put in specific format to achieve complete interformat conversion.
        """
        self.__Data = data


    #Wite Functions
    def write_pdb(self, filename: str) -> Union[bool, None]:
        """Write a PDB (.pdb) file from the Protein object.
        
        Args:
            filename (str): Name of the output file user wishes to assign.
        """
        with open(filename, 'w') as fh:
            #Annotations
            try:
                for i in self.get_data():
                    fh.write(i+'\n')
            except:
                None
            #Atoms part
            for num_,_ in enumerate(self):
                fh.write("Model\t"+str(num_)+'\n')
                for i in _.get_atoms():
                    fh.write("ATOM  %5s %-4s %3s %1s%4s    %8s%8s%8s%6s%6s         %-4s%2s%2s\n"%(i.get_id(), i.get_name(), i.get_parent().get_name(), i.get_parent().get_parent().get_id(), i.get_parent().get_id(), around(i.get_location()[0],decimals=3).real, around(i.get_location()[1],decimals=3).real, around(i.get_location()[2],decimals=3).real, i.get_occupancy(), round(i.get_bfactor(),2), '', i.get_element(), ''))
                fh.write("ENDMDL\n")
        return True
    
    def write_cif(self, filename: str) -> Union[bool, None]:
        """Write a PDBx/mmCIF (.cif) file from the Protein object.
        
        Args:
            filename (str): Name of the output file user wishes to assign.
        """
        with open(filename, 'w') as fh:
            #Annotations
            fh.write('data_' + filename + '\n#\n')
            if(self.__Data is not None):

                #To check what was the input format so that annotation can be written accordingly (currently only supports PDB an mmCIF) | if first line has '#' or '_', it is assumed to be mmCIF file; PDB otherwise.
                input_ftype = None
                first_characters_of_annotations = [i[0] for i in self.__Data if i != '']
                if('#' in first_characters_of_annotations and '_' in first_characters_of_annotations):
                    input_ftype = 'cif'
                else:
                    input_ftype = 'pdb'

                for numi,i in enumerate(self.__Data):
                    try:
                        if(input_ftype=='cif'):
                            fh.write(i+'\n')
                        elif(input_ftype=='pdb'):
                            fh.write( '_annotation_index_'+str(numi)+' "'+i+'"\n' )
                    except:
                        None
            fh.write('#\nloop_\n')
            #'_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol', '_atom_site.label_atom_id', '_atom_site.label_alt_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_entity_id', '_atom_site.label_seq_id', '_atom_site.pdbx_PDB_ins_code', '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z', '_atom_site.occupancy', '_atom_site.B_iso_or_equiv', '_atom_site.pdbx_formal_charge', '_atom_site.auth_seq_id', '_atom_site.auth_comp_id', '_atom_site.auth_asym_id', '_atom_site.auth_atom_id', '_atom_site.pdbx_PDB_model_num'
            cols = ['_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol', '_atom_site.label_atom_id', '_atom_site.label_alt_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_entity_id', '_atom_site.label_seq_id', '_atom_site.pdbx_PDB_ins_code', '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z', '_atom_site.occupancy', '_atom_site.B_iso_or_equiv', '_atom_site.pdbx_formal_charge', '_atom_site.auth_seq_id', '_atom_site.auth_comp_id', '_atom_site.auth_asym_id', '_atom_site.auth_atom_id', '_atom_site.pdbx_PDB_model_num']

            for i in cols:
                fh.write(i + '\n')
            
            for num_,_ in enumerate(self):
                for i in _.get_atoms():
                    local_charge = i.get_charge()
                    if(i.get_charge() == '  '): local_charge = '?'
                    fh.write("ATOM\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n"%( i.get_id(), i.get_element(), i.get_name(), '.' , i.get_parent().get_name(), i.get_parent().get_parent().get_id() , '1', i.get_parent().get_id(), '?', around(i.get_location()[0],decimals=3).real, around(i.get_location()[1],decimals=3).real, around(i.get_location()[2],decimals=3).real, i.get_occupancy(), round(i.get_bfactor(),2), local_charge, i.get_parent().get_id(), i.get_parent().get_name(), i.get_parent().get_parent().get_id(), i.get_name(), num_+1  ) )

        return True
    
    def write_structure(self, filename: str, ftype: str='cif') -> Union[bool, None]:
        """Write the 'Protein' object to the file.
        
        CIF file format is default because it has more advantages over PDB format and PDB format is 'frozen'. Please read following for more information::
            https://www.wwpdb.org/documentation/file-formats-and-the-pdb

        Args:
            filename (str): Name of the output file user wishes to assign.
            ftype    (str): Format for the file (pdb / cif)
        """
        try:
            ftype = filename.split('.')[1]
        except:
            None
        
        if(ftype == 'cif'):
            self.write_cif(filename)
        elif(ftype == 'pdb'):
            self.write_pdb(filename)
        else:
            raise Exception('Please provide appropriate "ftype" argument. (cif/pdb).')

        return True