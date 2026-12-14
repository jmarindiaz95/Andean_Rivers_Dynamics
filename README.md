# Andean Rivers Dynamics

Sentinel-1 (2016–2026) monthly dynamics of Andean–Amazon river valleys: water, bare sediment, pioneer and closed vegetation, per-pixel event dating (bar exposure, colonization, erosion), and process metrics aggregated to **any** spatial unit (valleys, sub-units, windows).

Design rule: everything is computed **per pixel on a fixed 20 m grid along a river corridor**, split into fixed 20 km tiles. Valley units are applied only at the end by `aggregate_units.py`, so redrawing valleys or adding sub-units never requires reprocessing imagery.

## Layout
| Path | Contents |
|---|---|
| `pipeline/make_tiles_global.py` | one non-overlapping 20 km grid for all rivers, each tile in its own UTM zone |
| `pipeline/make_tiles.py` | single-river corridor tiles (used for the first Ucayali run) |
| `pipeline/run_tile.sh` | one tile end to end: download → composites → classes → events |
| `pipeline/s1_window_download.py` | Sentinel-1 RTC from Microsoft Planetary Computer (20 m, VV/VH, resumable) |
| `pipeline/s1_window_pipeline.py` | Sentinel-1C/1D → 1A correction, monthly composites, classes, event dating |
| `pipeline/check_tiles.py` | quality check of all tiles before aggregation (missing, errors, months of data, tiles needing the Sentinel-1C correction) |
| `pipeline/pooled_correction.py` | Sentinel-1C/1D → 1A mapping pooled from many tiles, for tiles without own 1A/1C pairs |
| `pipeline/glofas_download.py` | GloFAS v5 daily discharge 2015–2026 over all corridors (one file per month; needs `~/.cdsapirc`) |
| `pipeline/glofas_units.py` | daily/monthly discharge and hydrological metrics per unit (main-channel cell = highest mean discharge in the unit) |
| `pipeline/make_segments.py` | unit-free units: fixed 20 km along-valley segments per river (valley axis = smoothed centerline; km 0 = upstream) |
| `pipeline/dem_tile.py` | Copernicus DEM GLO-30 on each tile's 20 m radar grid |
| `pipeline/aggregate_units.py` | all metrics for any polygon layer (`UNIT_FILTER=field=value` for a subset) |
| `slurm/` | job array for tiles; aggregation for one layer (`aggregate.slurm`) or one river per task (`aggregate_by_river.slurm`) |
| `tiles/tiles_all.*` | **1,861 tiles, all 16 rivers** (2.5 km download margin, 370,384 km²; UTM zones 17–22; ordered river by river, smallest first; excludes area already covered by `tiles_ucayali`) |
| `tiles/tiles_ucayali.*` | first Ucayali run (141 tiles, EPSG:32718) |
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

# ALL rivers (1,861 tiles, 40 at a time). If Sol caps array size (scontrol show config | grep MaxArraySize),
# submit in chunks with OFFSET, e.g. lines 1-1000 then 1001-1861:
sbatch -p htc -t 0-04:00 --array=1-1000%40 slurm/tiles_array.slurm tiles/tiles_all.gpkg
OFFSET=1000 sbatch -p htc -t 0-04:00 --array=1-861%40 slurm/tiles_array.slurm tiles/tiles_all.gpkg

# after the downloads: quality check (seconds, fine on the login node)
python3 pipeline/check_tiles.py /scratch/$USER/s1_tiles tiles/tiles_all.txt tiles/tiles_ucayali.txt

# tiles with Sentinel-1C data but no own correction pairs: pooled correction, then reprocess from raw clips (no download)
srun -p htc -q public -c 2 --mem=16G -t 2:00:00 python3 pipeline/pooled_correction.py /scratch/$USER/s1_tiles /scratch/$USER/s1_tiles/pooled_1C.npz 80
L=/scratch/$USER/s1_tiles/tiles_need_1C_correction.txt; N=$(wc -l < $L)
FORCE=1 POOLED_CORRECTION=/scratch/$USER/s1_tiles/pooled_1C.npz REBUILD_FROM=202504 TILE_LIST=$L \
  sbatch -p htc -t 0-02:00 --array=1-$N%40 slurm/tiles_array.slurm tiles/tiles_all.gpkg

# any unit layer, one river per task
sbatch --array=1-16 slurm/aggregate_by_river.slurm /scratch/$USER/units/valleys.shp UNIT_ID river results_valleys

# river discharge (GloFAS): download once for the whole region, then extract for any unit layer
pip install xarray netCDF4 dask cdsapi        # once, in s1env
sbatch slurm/glofas.slurm                     # resubmit if it times out; finished months are skipped
python3 pipeline/glofas_units.py /scratch/$USER/ancillary/glofas UNITS.gpkg UNIT_FIELD results_hydro

# elevation (Copernicus DEM) on every tile
cat tiles/tiles_all.txt tiles/tiles_ucayali.txt > /scratch/$USER/s1_tiles/all_tile_ids.txt
N=$(wc -l < /scratch/$USER/s1_tiles/all_tile_ids.txt); sbatch --array=1-$N%60 slurm/dem_array.slurm

# any unit layer, any time
sbatch slurm/aggregate.slurm /path/to/units.shp UNIT_FIELD results_units

# updates
git pull
```
Options: `ROOT=/scratch/$USER/other sbatch ...` changes the output root; `KEEP_RAW=0` deletes raw clips after compositing.
New river: `python3 pipeline/make_tiles.py valleys.shp RIO Marañón mar 5` → `tiles/tiles_mar.gpkg/.txt`, then the same array with that file and `--array=1-N`.

## Notes
- Sentinel-1C reads ~2 dB darker than 1A over water (sensor noise floor). Each tile fits its own quantile mapping from same-orbit 1A/1C pairs; tiles without pairs use the pooled mapping (tested: results match a tile's own fit within 0.2 km² and 0.005 in colonization probability).
- Tiles carry their UTM zone (`epsg` column); outputs are written in that zone. `aggregate_units.py` pools pixels across zones and works cell by cell (about 1 GB of memory whatever the unit size).
- Jobs use `-p public -q public` (shared Sol nodes, up to 7 days). Build the conda environment inside an interactive job: login nodes kill large solves.
- If compute nodes have no internet, run the download step on a login/data-transfer node.
- Fixed thresholds (dB): water VV < −16 & VH < −20; bare VH < −20 & VV ≥ −16; pioneer −20 ≤ VH < −15; closed vegetation VH ≥ −15. Rough water near the Andean front is under-detected; `WATER_VV` / `WATER_VH` environment variables allow a sensitivity run.
- Metrics per unit: category areas, exposure→pioneer/closed lags, Kaplan–Meier colonization, colonization by first-year exposure, annual transitions and erodibility in a 1 km active belt (distance computed on the mosaic), eroded area per year, reworking time, reworking/stabilization ratio, exposure→erosion lag with permutation test.
