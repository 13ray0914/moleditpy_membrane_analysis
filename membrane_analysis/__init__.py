PLUGIN_NAME = "Membrane Analysis"
PLUGIN_VERSION = "1.1.5"
PLUGIN_AUTHOR = "13ray0914"
PLUGIN_LICENSE = "LGPL-3.0-or-later"
PLUGIN_DESCRIPTION = "Analyze the structure, density, and lateral dynamics of planar lipid bilayers."
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0,<6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.11,<3.15"
PLUGIN_TAGS = ["Analysis", "Visualization"]
PLUGIN_DEPENDENCIES = ["MDAnalysis>=2.10,<3", "numpy", "scipy", "matplotlib>=3.8"]


def initialize(context):
    def open_analysis():
        dialog = context.get_window("membrane_analysis")
        if dialog is None:
            from .dialog import AnalysisDialog
            dialog = AnalysisDialog(context.get_main_window())
            context.register_window("membrane_analysis", dialog)
        dialog.use_viewer_files(only_if_empty=True)
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()

    context.add_plugin_menu("Analysis/Membrane Analysis", open_analysis)
