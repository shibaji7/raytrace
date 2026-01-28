#!/usr/bin/env python3

"""Generate a curved-Earth HF ray-trace plot from a saved simulation."""

import argparse
import os
import sys
from pathlib import Path

from dateutil import parser as dparser
from scipy.io import loadmat

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from rt import utils  # type: ignore  # noqa: E402
from rt.rays import Plots  # type: ignore  # noqa: E402
from rt.rt2d import RadarBeam2dTrace  # type: ignore  # noqa: E402


def _parse_args():
    parser = argparse.ArgumentParser(
        description="Plot HF rays on top of curved-Earth electron-density arches."
    )
    parser.add_argument(
        "--cfg",
        default="cfg/rt2d_iri_2015_flare.json",
        help="Configuration file used for the simulation run.",
    )
    parser.add_argument(
        "--event",
        help="ISO8601 timestamp to plot (defaults to cfg.event).",
    )
    parser.add_argument(
        "--beam",
        type=int,
        help="Override beam from the configuration file.",
    )
    parser.add_argument(
        "--kind",
        choices=["pf", "edens", "ref_indx"],
        default="edens",
        help="Quantity used for the color mesh background.",
    )
    parser.add_argument(
        "--elv-range",
        nargs=2,
        type=float,
        metavar=("MIN", "MAX"),
        help="Limit plotted elevation angles to the provided range.",
    )
    parser.add_argument(
        "--zoom",
        nargs=4,
        type=float,
        metavar=("GR_MIN", "GR_MAX", "H_MIN", "H_MAX"),
        help="Optional zoom window in km for ground range and height.",
    )
    parser.add_argument(
        "--output",
        help="Path for the output PNG (defaults to the run folder).",
    )
    return parser.parse_args()


def _load_trace(cfg, event, beam):
    base_output = os.path.join(cfg.project_save_location, cfg.project_name)
    trace = RadarBeam2dTrace(
        event,
        cfg.rad,
        beam,
        cfg,
        cfg.model,
        base_output,
    )
    if not os.path.exists(trace.edensity_file):
        raise FileNotFoundError(
            f"Missing electron density file: {trace.edensity_file}. "
            "Run simulate.py before plotting."
        )
    if not os.path.exists(trace.sim_fname):
        raise FileNotFoundError(
            f"Missing ray-trace file: {trace.sim_fname}. "
            "Run simulate.py before plotting."
        )
    density = loadmat(trace.edensity_file)["ne"]
    trace.load_rto(density)
    return trace


def main():
    args = _parse_args()
    cfg = utils.read_params_2D(args.cfg)
    beam = args.beam if args.beam is not None else cfg.beam
    event = dparser.isoparse(args.event) if args.event else dparser.isoparse(cfg.event)
    trace = _load_trace(cfg, event, beam)
    plotter = Plots(event, cfg, trace, cfg.rad, beam)
    zoom = None
    if args.zoom:
        zoom = [[args.zoom[0], args.zoom[1]], [args.zoom[2], args.zoom[3]]]
    plotter.lay_rays(kind=args.kind, zoomed_in=zoom, elv_range=args.elv_range)
    output = (
        Path(args.output)
        if args.output
        else Path(trace.folder) / f"{event.strftime('%H%M')}_curved.png"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    plotter.save(str(output))
    plotter.close()
    print(f"Saved curved-Earth ray plot to {output}")


if __name__ == "__main__":
    main()
