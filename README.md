# IDVA-StayCable-VIV

MATLAB code for the paper *Inerter-based mitigation of vortex-induced vibration in a sagged stay cable near internal resonance* by E. Basta and O. Barry, Department of Mechanical Engineering, Virginia Tech.

## Contents

- `IDVA_StayCable_VIV.m` performs the calculations of the paper and draws Figs. 2 to 15. Fig. 1 is a schematic and is not included.
- `Figures/data` holds the stored results of the slow sections.
- `Figures` holds the figures drawn by the code.

## Use

Run `IDVA_StayCable_VIV.m` in MATLAB R2020a or later. No toolbox is needed. The file can be run from top to bottom or section by section, starting with Parts 1 to 4.

The slow sections load their stored results. Set `S.recompute = true` at the top of the file to compute them again.

The notation and equation numbers are those of the paper. In Figs. 3, 6 and 7, the sweep markers are computed at slightly different wind speeds from those in the paper, and the response curves are the same.

## Citation

Please cite the paper if you use this code.

## Licence

MIT, see `LICENSE`.
