# Codebook: Variables 

## Project setup variables

| Variable | Description |
|---|---|
| `packages` | List of R packages required for the script. |
| `inst` | Logical TRUE/FALSE vector showing which packages are already installed. |
| `project` | Project name/code. Here it is `"EF"` meaning Eastern Flyway. |
| `path` | Main covariates folder path. Used to store/read covariate-related outputs. |
| `grid_d` | Path to the dissolved project boundary shapefile. |
| `tilespath` | Folder path where current raster grid tiles are stored. |
| `oldtilespath` | Folder path where older raster grid tiles are stored. |
| `tiles` | List of current `.tif` tile file paths. |
| `oldtiles` | List of old `.tif` tile file paths. |
| `rastergrid` | Main raster grid loaded from `ef_rastergrid.tif`. Defines the base grid structure. |

## Output folder variables

| Variable | Description |
|---|---|
| `dynamic_RDS/` | Folder created to store dynamic covariate RDS files. Dynamic covariates change over time. |
| `static_RDS/` | Folder created to store static covariate RDS files. Static covariates do not change over time. |

## Geographic covariate file variables

| Variable | Description |
|---|---|
| `dcoastfile` | Coastline shapefile name used to calculate distance to coast. |
| `driverfile` | River/stream shapefile name used to calculate distance to rivers/streams. |
| `dlakefile` | Lake shapefile name used to calculate distance to lakes. |
| `dlakepath` | Folder path where lake shapefile is stored. |
| `driverpath` | Folder path where river shapefile is stored. |
| `dcoastpath` | Folder path where coastline shapefile is stored. |

## Radar-related variables

| Variable | Description |
|---|---|
| `radars_all` | Dataframe containing radar station information read from CSV. Later filtered to Atlantic flyway. |
| `radars` | Vector/list of radar station IDs used in this project. |
| `USA` | Yes/no flag showing whether USA-specific data/settings should be used. |
| `radarpath` | Folder path where radar summary/base grid files are stored. |
| `season` | Season selected for analysis. Here it is `"Winter"`. |
| `period` | Time-period labels based on selected season, such as early/late months. |
| `intersectTF` | TRUE/FALSE flag showing whether intersect files already exist. |
| `basepath` | Base project data folder path. |
| `interpath` | Folder path where intersect files are stored. |

## DEM / elevation variables

| Variable | Description |
|---|---|
| `n` | Number/chunking-related value used for DEM processing. |
| `demdir` | Folder path where DEM data is stored. |
| `demchunk` | Yes/no flag for whether large DEM should be split into chunks. |
| `dem` | DEM raster downloaded/read using `FedData`. |
| `gridt` | Modeling grid transformed to match DEM CRS. |
| `demm` | DEM cropped to the modeling grid area. |
| `grid_ff` | Rasterized version of the modeling grid, used for zonal statistics. |
| `allDT2` | Table containing grid cell ID and average ground elevation. |
| `groundht` | Mean ground height/elevation for each grid cell. |
| `rel_elev` | Relative elevation, calculated as radar antenna height minus ground height. |

## Weather / MODIS variables

| Variable | Description |
|---|---|
| `years` | Years used for weather/MODIS processing: 2019 to 2023. |
| `months` | Months used for processing: November, December, January, February, March. |
| `sdate` | Start date for MODIS download/processing. |
| `edate` | End date for MODIS download/processing. |
| `modisloop` | Yes/no flag for looping through MODIS dates/months. |
| `productwet` | MODIS product used for soil wetness, `MCD43A4.061`. |
| `product` | MODIS product used for NDVI, `MYD13Q1.061`. |

## Landcover variables

| Variable | Description |
|---|---|
| `cwrite` | TRUE/FALSE flag for whether reclassified landcover rasters should be written. |
| `nasscompute` | Yes/no flag for whether NASS landcover should be computed. |
| `nass` | Controls whether to download/reclassify NASS or read existing files. |
| `nassbig` | Yes/no flag for whether NASS analysis should be partitioned. |

## Covariate selection flags

| Variable | Description |
|---|---|
| `ll` | Whether to calculate latitude/longitude. |
| `dcoast` | Whether to calculate distance to coast. Later also used as distance-to-coast values inside the block. |
| `dlakes` | Whether to calculate distance to lakes and streams. |
| `region` | Whether to include region/ecoregion covariate. |
| `partit` | Whether to create spatial partitions. |
| `dradar` | Whether to calculate distance to nearest radar. Later also used as distance-to-radar values inside the block. |
| `relev` | Whether to calculate relative elevation. |
| `alan` | Whether to include Artificial Light At Night covariate. |
| `wetness` | Whether to include soil wetness. |
| `snow` | Whether to include snow covariate. |
| `prism` | Whether to include PRISM weather data. |
| `ndvi` | Whether to include NDVI. |
| `ndvidloop` | Whether to download/process NDVI through a loop. |

## Tile-loop variables

| Variable | Description |
|---|---|
| `t` | Loop index for each tile. |
| `tilename` | Clean tile name without folder path and `.tif` extension. |
| `tgrid` | Current raster tile loaded and trimmed. |
| `my_grid_static` | Main dataframe/table for static covariates for the current tile. One row = one grid cell. |
| `tilepoints` | Point version of the raster tile; one point per grid cell centroid. |
| `spatial_vector` | `tilepoints` reprojected to latitude/longitude CRS. |
| `ll2` | Dataframe containing longitude and latitude values. |
| `lon_e` | Longitude/easting coordinate column added to `my_grid_static`. |
| `lat_n` | Latitude/northing coordinate column added to `my_grid_static`. |

## Distance-to-coast variables

| Variable | Description |
|---|---|
| `tgridcrop` | Cropped version of tile raster, matching valid tile cell area. |
| `tgridextend` | Extended tile raster with buffer around tile, used to include nearby coast/lake/river features. |
| `coast` | Coastline vector layer read from shapefile. |
| `coastc` | Cropped coastline layer within the extended tile area. |
| `dcoast` | Distance from each grid cell centroid to nearest coastline, in km, capped at 100 km. |

## Distance-to-lake/river variables

| Variable | Description |
|---|---|
| `prox` | Proximity raster storing distance to nearest lake or river. |
| `ptextract` | Extracted distance values from proximity raster at tilepoint locations. |
| `dlakes` | Distance to nearest lake, converted from meters to kilometers. |
| `drivers` | Distance to nearest river/stream, converted from meters to kilometers. |

## Distance-to-radar variables

| Variable | Description |
|---|---|
| `sub` | NEXRAD dataframe after removing duplicate radar sites. |
| `nex` | Filtered radar dataframe containing only project-specific radar stations. |
| `spdf` | Spatial vector point layer of radar locations. |
| `dradar` | Distance from each grid cell to nearest radar, in kilometers. |

## Partition variables

| Variable | Description |
|---|---|
| `pixel` | Grid resolution in meters. Here `250`. |
| `space` | Partition spacing in number of cells. Here `20`, meaning 5 km spacing. |
| `a` | Sequence of x positions across the tile. |
| `b` | Sequence of y positions across the tile. |
| `c` | x-offset values from 0 to 19. |
| `d` | y-offset values from 0 to 19. |
| `partition()` | Custom function that assigns partition IDs based on x/y offset. |
| `output` | Table containing partition lookup values. |
| `cen` | Tilepoints with grid ID and rounded UTM coordinate indexes. |
| `utme` | Rounded UTM easting/grid x index. |
| `utmn` | Rounded UTM northing/grid y index. |
| `partition` | Spatial partition number assigned to each grid cell. |









---------------------------------------------
## File and Folder Structure

This is the main covariates data folder. Stored in variable: `path`

```text
/home/shared_dir/s3bucket/EF/data/covariates/
```

---

This is the dissolved boundary shapefile. Stored in variable: `grid_d`

```text
/home/shared_dir/s3bucket/EF/data/EF_boundary.shp
```

---

This is the main raster grid file. Loaded into variable: `rastergrid`

```text
/home/shared_dir/s3bucket/EF/data/ef_rastergrid.tif
```

---

This is the folder containing current raster grid tiles. Stored in variable: `tilespath`

```text
/home/shared_dir/s3bucket/EF/data/grid_tiles/
```

---

This is the folder containing old raster grid tiles. Stored in variable: `oldtilespath`

```text
/home/shared_dir/s3bucket/EF/data/grid_tiles_old/
```

---

This is the folder where static covariate outputs are saved. Created using: `path`

```text
/home/shared_dir/s3bucket/EF/data/covariates/static_RDS/
```

Each tile output file is saved as:

```text
/home/shared_dir/s3bucket/EF/data/covariates/static_RDS/<tilename>_grid_static.rds
```

---

This is the folder where dynamic covariate outputs are saved. Created using: `path`

```text
/home/shared_dir/s3bucket/EF/data/covariates/dynamic_RDS/
```

---

This is the coastline shapefile path. Built from variables: `dcoastpath` + `dcoastfile`

```text
C:/Users/Owner/Desktop/Waterfowl/data/coastal_waters_North_America_simple_line.shp
```

---

This is the river/stream shapefile path. Built from variables: `driverpath` + `driverfile`

```text
C:/Users/Owner/Desktop/Waterfowl/data/rivers_streams_poly.shp
```

---

This is the lake shapefile path. Built from variables: `dlakepath` + `dlakefile`

```text
C:/Users/Owner/Desktop/Waterfowl/data/lakes.shp
```

---

This is the lake proximity raster (distance to nearest lake). Loaded into variable: `prox`

```text
/home/shared_dir/s3bucket/EF/data/covariates/EF_lakes_all.tif
```

---

This is the river proximity raster (distance to nearest river). Loaded into variable: `prox`

```text
/home/shared_dir/s3bucket/EF/data/covariates/EF_rivers_all.tif
```

---

This is the radar metadata file. Loaded into variable: `radars_all`

```text
/home/shared_dir/s3bucket/EF/data/eastern_flyways_radars_update.csv
```

---

This is the radar summary/base grid folder. Stored in variable: `radarpath`

```text
/home/shared_dir/s3bucket/EF/basegrids/
```

---

This is the folder containing spatial intersect files. Stored in variable: `interpath`

```text
/home/shared_dir/s3bucket/EF/data/intersects/
```

---

This is the DEM data folder. Stored in variable: `demdir`

```text
C:/Users/Owner/Desktop/Waterfowl/EF/dem/
```

---

This is the DEM chunk folder (created during processing if `demchunk = "y"`)

```text
/home/shared_dir/s3bucket/EF/data/covariates/DEM/
```

---

This is the saved DEM summary file (mean elevation per grid cell)

```text
C:/Users/Owner/Desktop/Waterfowl/EF/dem/dem.rds
```


# Final Output Produced So Far

For every tile, the script creates one static RDS file:

```text
/home/shared_dir/s3bucket/EF/data/covariates/static_RDS/<tilename>_grid_static.rds
```

Each file contains a table like:

```text
id | lon_e | lat_n | dcoast | dlakes | drivers | dradar | partition | ...
```

Each row represents one grid cell in that tile.
