"""
Explore the design space of a planar PCB transformer.

The following steps are performed:
    - evaluate all the design points composing the design space
    - discard the designs that cannot be built inside the envelope
    - rank the feasible designs with respect to the total losses
    - extract the trade-off between the core and the copper losses

The results are written into a CSV file and plotted.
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
from ptx import study as ptx_study  # noqa: E402

# get a logger
LOGGER = scilogger.get_logger(__name__, "ptx")

# get the path of the folder
PATH_ROOT = os.path.dirname(os.path.abspath(__file__))


def _get_parser():
    """
    Parse the command line arguments.
    """

    parser = argparse.ArgumentParser(description="Explore the design space of a planar PCB transformer.")
    parser.add_argument("--design", default=os.path.join(PATH_ROOT, "config", "design.yaml"), help="reference design specification")
    parser.add_argument("--sweep", default=os.path.join(PATH_ROOT, "config", "sweep.yaml"), help="design space definition")
    parser.add_argument("--tolerance", default=os.path.join(PATH_ROOT, "config", "tolerance.yaml"), help="solver options")
    parser.add_argument("--output", default=os.path.join(PATH_ROOT, "output"), help="folder for the results")
    parser.add_argument("--no-plot", action="store_true", help="do not create the plots")

    return parser.parse_args()


def _get_plot(summary_list, name, folder):
    """
    Create the plots describing the design space exploration.
    """

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    (fig, axes) = plt.subplots(1, 2, figsize=(15, 6.0))
    ptx_report.get_sweep_plot(summary_list, name, axes[0])
    sca = ptx_report.get_pareto_plot(summary_list, axes[1])
    fig.colorbar(sca, ax=axes[1], label="total losses (W)")
    fig.tight_layout()

    filename = os.path.join(folder, "sweep.png")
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
    sweep_def = scisave.load_config(args.sweep)

    # evaluate the design space
    with LOGGER.BlockTimer("explore the design space"):
        summary_list = ptx_study.run_sweep(data_spec, data_tolerance, sweep_def)

    # create the report
    LOGGER.info("create the report")
    name_list = list(sweep_def["variable"])
    txt = ptx_report.get_sweep_text(summary_list, name_list)
    print(txt)

    filename = os.path.join(args.output, "sweep.txt")
    with open(filename, "w", encoding="utf-8") as fid:
        fid.write(txt)
    LOGGER.info("report written: %s", filename)

    filename = os.path.join(args.output, "sweep.csv")
    ptx_report.get_csv(summary_list, filename)
    LOGGER.info("results written: %s", filename)

    # display the best design and the Pareto front
    ranking = ptx_study.get_ranking(summary_list)
    if len(ranking) == 0:
        LOGGER.error("no feasible design was found")
        sys.exit(1)

    LOGGER.info("best design: %.3f W", ranking[0]["p_total"])
    for name in name_list:
        LOGGER.info("    %s = %s", name, ranking[0][name])

    pareto = ptx_study.get_pareto(summary_list)
    LOGGER.info("Pareto front (core losses against copper losses): %d designs", len(pareto))

    # create the plots
    if not args.no_plot:
        LOGGER.info("create the plots")
        filename = _get_plot(summary_list, sweep_def["plot_variable"], args.output)
        LOGGER.info("plot written: %s", filename)
