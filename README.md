# Andean Rivers Dynamics

Sentinel-1 (2016–2026) monthly dynamics of Andean–Amazon river valleys: water, bare sediment, pioneer and closed vegetation, per-pixel event dating (bar exposure, colonization, erosion), and process metrics aggregated to **any** spatial unit (valleys, sub-units, windows).

Design rule: everything is computed **per pixel on a fixed 20 m grid along a river corridor**, split into fixed 20 km tiles. Valley units are applied only at the end by `aggregate_units.py`, so redrawing valleys or adding sub-units never requires reprocessing imagery.

## Layout
| Path | Contents |
|---|---|
| `pipeline/make_tiles.py` | corridor (valley union + buffer) → fixed 20 km tiles |
| `pipeline/run_tile.sh` | one tile end to end: download → composites → classes → events |
| `pipeline/s1_window_download.py` | Sentinel-1 RTC from Microsoft Planetary Computer (20 m, VV/VH, resumable) |
| `pipeline/s1_window_pipeline.py` | Sentinel-1C/1D → 1A correction, monthly composites, classes, event dating |
| `pipeline/aggregate_units.py` | all metrics for any polygon layer |
| `slurm/` | job array for tiles, aggregation job |
| `tiles/tiles_ucayali.*` | 141 Ucayali tiles (valley union + 5 km, 33,272 km²) |
| `tiles/tiles_mar.*` | 76 Marañón tiles (valley union + 10 km, 18,660 km²) |
| `tiles/tiles_hua.*` | 34 Huallaga tiles (valley union + 10 km, 7,259 km²) |
| `pilots/` | scripts behind the Marañón M4 part 5 and Ucayali U1/U5 pilots |

Imagery and outputs are not stored here (see `.gitignore`); they live on Sol scratch.

## Sol quick start
```bash
ssh <your_user>@login.sol.rc.asu.edu
git clone <this repository's URL>
cd Andean_Rivers_Dynamics
srun -p public -q public -c 4 --mem=16G -t 1:00:00 --pty bash   # environment is built on a compute node
module load mamba/latest
mamba env create -f environment.yml            # once, then: exit

# test one tile (also checks internet access from compute nodes)
sbatch --array=70 slurm/tiles_array.slurm tiles/tiles_ucayali.gpkg
ls /scratch/$USER/s1_tiles/*/out_*/             # classes_*.tif, events_*.tif, summary.json

# whole river, 20 tiles at a time
sbatch --array=1-141%20 slurm/tiles_array.slurm tiles/tiles_ucayali.gpkg

# any unit layer, any time
sbatch slurm/aggregate.slurm /path/to/units.shp UNIT_FIELD results_units

# updates
git pull
```
Options: `ROOT=/scratch/$USER/other sbatch ...` changes the output root; `KEEP_RAW=0` deletes raw clips after compositing.
New river: `python3 pipeline/make_tiles.py valleys.shp RIO Marañón mar 5` → `tiles/tiles_mar.gpkg/.txt`, then the same array with that file and `--array=1-N`.

## Notes
- Jobs use `-p public -q public` (shared Sol nodes, up to 7 days). Build the conda environment inside an interactive job: login nodes kill large solves.
- If compute nodes have no internet, run the download step on a login/data-transfer node.
- Fixed thresholds (dB): water VV < −16 & VH < −20; bare VH < −20 & VV ≥ −16; pioneer −20 ≤ VH < −15; closed vegetation VH ≥ −15. Rough water near the Andean front is under-detected; `WATER_VV` / `WATER_VH` environment variables allow a sensitivity run.
- Metrics per unit: category areas, exposure→pioneer/closed lags, Kaplan–Meier colonization, colonization by first-year exposure, annual transitions and erodibility in a 1 km active belt (distance computed on the mosaic), eroded area per year, reworking time, reworking/stabilization ratio, exposure→erosion lag with permutation test.
