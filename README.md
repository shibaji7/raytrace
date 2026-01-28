# raytrace
Ray-Trace Event Analysis using PHaRLAP

## Plotting curved-Earth HF rays

`Projects/examples/plot_curved_rays.py` loads a completed 2-D simulation and overlays the traced HF rays on top of the curved-Earth electron-density arches (height vs. ground range). Run it after `simulate.py` has generated the `.mat` files:

```bash
python Projects/examples/plot_curved_rays.py \
    --cfg cfg/rt2d_iri_2015_flare.json \
    --event 2015-03-11T16:10 \
    --beam 11 \
    --kind edens \
    --zoom 600 1400 100 300
```

The script writes a PNG into the run folder by default; use `--output` to place the file elsewhere. Elevation angle filtering (`--elv-range MIN MAX`) and different color quantities (`pf`, `edens`, `ref_indx`) are also supported.
