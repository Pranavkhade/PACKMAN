import importlib.util
from pathlib import Path
import unittest

try:
    if any(
        importlib.util.find_spec(module_name) is None
        for module_name in ("altair", "py3Dmol", "stmol", "streamlit")
    ):
        raise ImportError("Optional Streamlit dependencies are missing.")
    from streamlit.testing.v1 import AppTest
except ImportError:
    AppTest = None


@unittest.skipIf(AppTest is None, "Streamlit app dependencies are not installed.")
class TestStreamlitApp(unittest.TestCase):
    def test_hdanm_reports_missing_hng_file(self):
        app_path = (
            Path(__file__).resolve().parents[3]
            / "additional codes"
            / "streamlit_app.py"
        )
        app = AppTest.from_file(str(app_path)).run(timeout=20)
        app.sidebar.radio[0].set_value("📊 hdANM Analysis").run(timeout=20)
        run_button = next(
            button
            for button in app.button
            if button.label == "Run hdANM Analysis"
        )
        run_button.click().run(timeout=20)

        self.assertFalse(app.exception)
        self.assertTrue(
            any("Upload an HNG file" in message.value for message in app.error)
        )

    def test_entropy_results_survive_exclusion_checkbox_rerun(self):
        app_path = (
            Path(__file__).resolve().parents[3]
            / "additional codes"
            / "streamlit_app.py"
        )
        app = AppTest.from_file(str(app_path)).run(timeout=20)
        app.sidebar.radio[0].set_value("📈 Packing Entropy").run(timeout=20)

        results = [
            {
                "Frame": 0,
                "Chain": "A",
                "Residue_ID": 1,
                "Residue_Name": "ALA",
                "Packing_Entropy": 1.25,
            },
            {
                "Frame": 0,
                "Chain": "A",
                "Residue_ID": None,
                "Residue_Name": "Frame Total",
                "Packing_Entropy": 1.25,
            },
            {
                "Frame": 0,
                "Chain": "NORMALIZED",
                "Residue_ID": None,
                "Residue_Name": "Normalized (3N-6)",
                "Packing_Entropy": 0.1,
            },
        ]
        app.session_state["packing_entropy_results"] = results
        app.session_state["packing_entropy_probe_size"] = 1.4
        app.session_state["packing_entropy_onsphere_points"] = 30
        app.session_state["packing_entropy_source_name"] = "test"
        app.run(timeout=20)

        checkbox = next(
            widget
            for widget in app.checkbox
            if widget.key == "packing_entropy_exclude_ALA"
        )
        checkbox.set_value(True).run(timeout=20)

        self.assertFalse(app.exception)
        self.assertTrue(
            app.session_state["packing_entropy_exclude_ALA"]
        )
        self.assertEqual(app.session_state["packing_entropy_results"], results)


if __name__ == "__main__":
    unittest.main()
