"""
Evaluate a single planar PCB transformer design.

The following steps are performed:
    - resolve the design specification and derive the layout
    - mesh the geometry and solve the PEEC problem
    - extract the complete loss budget
    - create a text report and the corresponding plots

The layout, the loss budget, and the local core losses are plotted.
"""

__license__ = "Mozilla Public License Version 2.0"

import argparse
import os.path
import sys

import scilogger
import scisave

# make the toolkit importable when the script is called from anywhere
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ptx import report as ptx_report  # noqa: E402
from ptx import solve as ptx_solve  # noqa: E402

# get a logger
LOGGER = scilogger.get_logger(__name__, "ptx")

# get the path of the folder
PATH_ROOT = os.path.dirname(os.path.abspath(__file__))


def _get_parser():
    """
    Parse the command line arguments.
    """

    parser = argparse.ArgumentParser(description="Evaluate a planar PCB transformer design.")
    parser.add_argument("--design", default=os.path.join(PATH_ROOT, "config", "design.yaml"), help="design specification")
    parser.add_argument("--tolerance", default=os.path.join(PATH_ROOT, "config", "tolerance.yaml"), help="solver options")
    parser.add_argument("--output", default=os.path.join(PATH_ROOT, "output"), help="folder for the results")
    parser.add_argument("--no-plot", action="store_true", help="do not create the plots")

    return parser.parse_args()


def _get_plot(result, folder):
    """
    Create the plots describing the evaluated design.
    """

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    (fig, axes) = plt.subplots(1, 2, figsize=(15, 6.5))
    ptx_report.get_layout_plot(result, axes[0])
    ptx_report.get_budget_plot(result, axes[1])
    fig.tight_layout()

    filename = os.path.join(folder, "design.png")
    fig.savefig(filename, dpi=120)
    plt.close(fig)

    return filename


if __name__ == "__main__":
    # parse the arguments
    args = _get_parser()

    # create the output folder
    os.makedirs(args.output, exist_ok=True)

    # load the input files
    LOGGER.info("load the input data")
    data_spec = scisave.load_config(args.design)
    data_tolerance = scisave.load_config(args.tolerance)

    # evaluate the design
    with LOGGER.BlockTimer("evaluate the design"):
        result = ptx_solve.run_design(data_spec, data_tolerance)

    # create the report
    LOGGER.info("create the report")
    txt = ptx_report.get_text(result)
    print(txt)

    filename = os.path.join(args.output, "design.txt")
    with open(filename, "w", encoding="utf-8") as fid:
        fid.write(txt)
    LOGGER.info("report written: %s", filename)

    # create the plots
    if result["valid"] and not args.no_plot:
        LOGGER.info("create the plots")
        filename = _get_plot(result, args.output)
        LOGGER.info("plot written: %s", filename)

    # the exit code reflects the feasibility of the design
    sys.exit(0 if result["valid"] else 1)
