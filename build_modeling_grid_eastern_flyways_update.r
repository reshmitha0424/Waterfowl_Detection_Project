###########################################################
#  Add covariates and summarized radar data to 1-km (or   #
#  other cell size) grid and write out RDS files used for #
#  predictive modeling.  Due to the large size of the     #
#  files created, two RDS files can be output, 1. static  #
#  which contains only covariates that don't change and   #
#  2. dynamic which contains covariates that change every #
#  period/season.  The script then combines dynamic data  #
#  with radar data to create an RDS file for modeling and #
#  the static variables are added in later.               #
###########################################################                      
#############################################################################################################
## Step 1. Install and read in initial libraries
## Step 2. Setup paths and variables
## Step 3. Add covariates to modeling grid and write out RDS file(s)
## Step 4. Intersect bimonthly radar data with modeling grid and calculate weighted means
## Step 5. Merge and melt data into long format for bimonthly modeling
## Step 6. Output covariates as tifs (OPTIONAL)
#############################################################################################################

#################################################
# STEP 1. Install and read in initial libraries #
#################################################
{
  ## initial packages to install
  packages <- c("foreign","sf","rgdal","gtools","nngeo","data.table","purrr","stringr","terra","dplyr","tools","qgis")
  inst <- packages %in% installed.packages()
  if (length(packages[!inst])>0) install.packages(packages[!inst])
  lapply(packages,require,character.only=TRUE)
  
  #remotes::install_local('/home/shared_dir/scripts/SpaDES_2.0.9.tar.gz')
  library(SpaDES)
}
#####################################
# STEP 2. Setup paths and variables #
#####################################
{
  ##### set paths and project specific values
  project<-"EF"
  path<-paste0("/home/shared_dir/s3bucket/",project,"/data/covariates/")                                  ## standard start path used throughout 
  grid_d<-paste0("/home/shared_dir/s3bucket/",project,"/data/",project,"_boundary.shp")         ## dissolved vector grid
  tilespath<-paste0("/home/shared_dir/s3bucket/EF/data/grid_tiles/")
  oldtilespath<-paste0("/home/shared_dir/s3bucket/EF/data/grid_tiles_old/")
  tiles<-list.files(tilespath, pattern="*.tif",full.names = T)
  oldtiles<-list.files(oldtilespath, pattern="*.tif",full.names = T)
  #grid_wgs<-paste0("/home/shared_dir/",project,"/data/",project,"_grid_250m.shp")           ## vector grid
  rastergrid<-rast(paste0(dirname(path),"/",tolower(project),"_rastergrid.tif")) ## raster grid
  #rgridstar<-read_stars(paste0("/home/shared_dir/",project,"/data/",tolower(project),"_rastergrid.tif"))
  #rastergrid_extend<-extend(rastergrid,c(100,100))                                          ## expanded extent for distance and landcover metrics
  
  ## create directory for dynamic variables
  dir.create(paste0(path,"dynamic_RDS/"),mode="0777",showWarnings = F,recursive=T)
  dir.create(paste0(path,"static_RDS/"),mode="0777",showWarnings = F,recursive=T)
  
  ##### values for geographic covariates
  dcoastfile<-"coastal_waters_North_America_simple_line.shp"              ## name of file to calculate distance to coast
  driverfile<-"rivers_streams_poly.shp"                                          ## name of file to calculate distance to river
  dlakefile<-"lakes.shp"                                                  ## name of file to calculate distance to lake
  dlakepath<-paste0("C:/Users/Owner/Desktop/Waterfowl/data/")        ## path to lake shapefile
  driverpath<-paste0("C:/Users/Owner/Desktop/Waterfowl/data/")       ## path to river shapefile
  dcoastpath<-paste0("C:/Users/Owner/Desktop/Waterfowl/data/")                       ## path to coastl shapefile
  
  ##### values for corrective covariates
  #nexrad<-read.csv("C:/Users/Owner/Desktop/nexrad_site_list_with_utm.csv",stringsAsFactors = F)
  radars_all<-read.csv(paste0("/home/shared_dir/s3bucket/",project,"/data/eastern_flyways_radars_update.csv"),stringsAsFactors = F)
  #radars_all<-radars_all[radars_all$exclude=="n",]
  radars_all<-radars_all[radars_all$flyway=="Atlantic",]
  radars<-radars_all$radars
  USA <- "y"
  n<-5  ## if splitting grid into chunks for DEM analysis, how many?
  demdir<-paste0("C:/Users/Owner/Desktop/Waterfowl/",project,"/dem/")
  demchunk<-"y"  ## "y" if you want to split very large DEM into chunks 
  
  ##### values for weather covariates
  years<-c(2019:2023)
  months<-c("11","12","01","02","03")
  
  ##### values for landscape covariates
  
  ## soil wetness & NDVI
  sdate<-"2019/11/01"     ## start date for MODIS download in yyyy/mm/dd format (or set to NULL if you want to loop through dates)
  edate<-"2023/03/31"     ## end date for MODIS download in yyyy/mm/dd format (or set to NULL if you want to loop through dates)
  modisloop<-"y"          ## yes if you want to loop through dates (this will grab MODIS data for the entire month for all months and years indicated above)
  productwet<-"MCD43A4.061"            ## MODIS product for soil wetness (usually MCD43A4)
  product<-"MYD13Q1.061"         ## MODIS product for NDVI (usually MYD13Q1)
  
  ## landcover NASS
  cwrite<-F                                                   ## if TRUE, will write out reclassified landcover rasters for each landcover type
  
  ##### values for radar data
  radarpath<-paste0(dirname(dirname(path)),"/basegrids/")    ## path to where radar summaries are stored
  season<-'Winter'
  if (season == 'Fall') {period<-c('l_aug','e_sep','l_sep','e_oct','l_oct','e_nov')}
  if (season == 'Spring') {period<-c('e_mar','l_mar','e_apr','l_apr','e_may','l_may','e_jun')}
  if (season == 'Winter'){ period<-c('eNov','lNov','eDec','lDec','eJan', 'lJan','eFeb','lFeb','eMar','lMar')}
  
  intersectTF<-TRUE                                             ## are intersect files made? If yes, intersect<-TRUE, if not, intersect<-FALSE
  basepath<-paste0(dirname(path),"/")
  interpath<-paste0(dirname(path),"/intersects/") #path to where the intersect files are located
  
  ####################################################################
  ## Which covariates do you want to use?
  ## geographic covariates
  ll<-"y"                ## latitude and longitude in decimal degrees and UTM coordinates
  dcoast<-"y"            ## distance to coastline (including Great Lakes)  
  dlakes<-"y"            ## distance to lakes (excluding Great Lakes) and streams
  region<-"n"            ## regions (for AgriNerds use EPA Level 2 Ecoregions)
  partit<-"y"            ## build partitions of data subsets
  ## corrective covariates
  dradar<-"y"            ## distance to nearest radar
  relev<-"n"             ## relative elevation (height of n radar - ground height)
  
  ## landscape covariates
  alan<-"n"              ## distance to bright (>26) ALAN and size of clusters
  wetness<-"y"           ## soil wetness
  nasscompute<-"y"       ## NASS land cover
  nass<-"no"             ## "no" will download and reclassify NASS, "yes" will read in existing (already created) files
  nassbig<-"n"           ## Paritition NASS analysis?
  snow<-"y"              ## snow 
  prism<-"y"             ## PRISM weather data
  ndvi<-"y"              ## NDVI
  ndvidloop="y"          ## download NDVI data
  
  # disable writing xml associated with rasters
  #rgdal::setCPLConfigOption("GDAL_PAM_ENABLED", "FALSE")
  
  ## read in modeling grid
  #my_grid<-st_read(grid_wgs,stringsAsFactors = F)
  #my_grid_d<-st_read(grid_d)
  #ngrid<-st_transform(my_grid_d,crs="+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs")
  #bb<-st_bbox(ngrid)
}

###########################################################################
# STEP 3. Add covariates to modeling grid tiles and write out RDS file(s) #
# Jump to the end at any time to write out static/dynamic RDS files       #
###########################################################################
# loop through grid tiles
for (t in 1:length(tiles)){
  tilename<-file_path_sans_ext(basename(tiles[t]))
  tgrid<-terra::trim(rast(tiles[t]))
  if(!file.exists(paste0(path,"static_RDS/",tilename,"_grid_static.rds"))) {
    my_grid_static<-as.data.frame(tgrid)
    colnames(my_grid_static)<- c("id")
  } else {my_grid_static<-readRDS(paste0(path,"static_RDS/",tilename,"_grid_static.rds"))}
  ##############################################################################################
  ## static covariates that don't change over time
  ## lat/lon
  
  if (ll=="y"){
    tilepoints<-as.points(tgrid)
    spatial_vector<- project(tilepoints, "+proj=longlat +datum=WGS84")
    ll2<-as.data.frame(crds(spatial_vector))
    colnames(ll2)<-c("lon_e","lat_n")
    my_grid_static<-cbind(my_grid_static,ll2)
    rm(ll2, spatial_vector)
    gc()
  }
  
  ## distance to coast (up to 100 km)
  
  if (dcoast=="y"){
    if (!exists("tilepoints")) {tilepoints<-as.points(tgrid)}
    if (!exists("tgridextend")) {
      tgridcrop<-crop(tgrid,tilepoints)
      tgridextend<-terra::extend(tgridcrop,c(400,400))
    }
    coast<-vect(paste0(dcoastpath, dcoastfile))
    ## transform layer to match grid, crop, intersect and get distance from grid cell centroids
    coast<-project(coast,crs(tilepoints))
    coastc<-crop(coast,tgridextend)
    if (length(coastc)>0){ dcoast <- distance(tilepoints, coastc, pairwise = FALSE, unit = "km")
    my_grid_static<-cbind(my_grid_static,dcoast)
    my_grid_static$dcoast[my_grid_static$dcoast>100]<-100
    } else {my_grid_static$dcoast<-100}
    rm(coast,coastc)
    #if(exists("dcoast")){rm(dcoast)}
    gc()
  }
  
  ## distance to nearest lake and streams (up to 100 km)
  
  if (dlakes=="y"){
    if (!exists("tilepoints")) {tilepoints<-as.points(tgrid)}
    if (!exists("tgridextend")) {
      tgridcrop<-crop(tgrid,tilepoints)
      tgridextend<-terra::extend(tgridcrop,c(400,400))
    }
    ## read in lake and river layers
    #lakes<-vect(paste0(dlakepath,dlakefile))
    #lakes<-project(lakes,crs(tgridextend))
    #lakes<-crop(lakes,tgridextend)
    #lakes2<-terra::rasterize(lakes,tgridextend)  
    
    ## create proximity rasters for lakes
    #gdal_proximity(lakes2,BAND=1,VALUES=1,UNITS="Georeferenced coordinates",DATA_TYPE=6,OUTPUT=paste0(path,project,"_lakes.tif"))
    #prox<-rast(paste0(path,project,"_lakes.tif"))
    prox<-rast(paste0(path,project,"_lakes_all.tif"))
    
    # extract raster data to grid points
    ptextract<-raster::extract(prox,tilepoints)
    colnames(ptextract)<-c("fid","dlakes")
    ptextract$dlakes<-ptextract$dlakes/1000 
    
    my_grid_static<-cbind(my_grid_static,ptextract$dlakes)
    names(my_grid_static)[names(my_grid_static) == 'ptextract$dlakes'] <- 'dlakes'
    rm(lakes,lakes2,prox,ptextract)
    #my_grid_static$dlake[my_grid_static$dlake>100]<-100
    #} else {my_grid_static$dlake<-100}
    
    #rivers<-vect(paste0(driverpath,driverfile))
    #rivers<-project(rivers,crs(tgridextend))
    #rivers<-crop(rivers,tgridextend)
    #rivers2<-terra::rasterize(rivers,tgridextend)  
    
    ## create proximity rasters for rivers
    #gdal_proximity(rivers2,BAND=1,VALUES=1,UNITS="Georeferenced coordinates",DATA_TYPE=6,OUTPUT=paste0(path,project,"_rivers.tif"))
    #prox<-rast(paste0(path,project,"_rivers.tif"))
    prox<-rast(paste0(path,project,"_rivers_all.tif"))
    
    # extract raster data to grid points
    ptextract<-raster::extract(prox,tilepoints)
    colnames(ptextract)<-c("fid","drivers")
    ptextract$drivers<-ptextract$drivers/1000 
    
    my_grid_static<-cbind(my_grid_static,ptextract$drivers)
    names(my_grid_static)[names(my_grid_static) == 'ptextract$drivers'] <- 'drivers'
    rm(rivers,rivers2,prox,ptextract)
    gc()
  } 
  
  ## distance to nearest radar (terra compatible)
  
  if (dradar=="y"){
    
    ## subset nexrad file for your radars and make points for each radar
    sub<-nexrad[!duplicated(nexrad$SITE),]
    nex<-sub[grep(paste0(radars,collapse="|"), sub$SITE),]
    spdf <- vect(nex, geom= c("LONGITUDE_W","LATITUDE_N"), crs = "+proj=longlat +datum=WGS84")
    spdf<-project(spdf,tgrid)
    if (!exists("tilepoints")) {tilepoints<-as.points(tgrid)}
    dradar<-as.data.frame(nearest(tilepoints, spdf, pairs=FALSE))
    my_grid_static$dradar <-dradar$distance/1000
    rm(sub,nex,spdf)
    gc()
    
  } 
  
  ## relative elevation using DEM (not terra compatible)
  
  if (relev=="y"){
    
    packages <- c("utils", "SpaDES","fasterize")
    #packages<-c("gdalUtils","data.table")
    inst <- packages %in% installed.packages()
    if (length(packages[!inst])>0) install.packages(packages[!inst])
    lapply(packages,require,character.only=TRUE)
    #install.packages("devtools")
    #devtools::install_github("ropensci/FedData")
    library(FedData)
    
    if (USA=="y"){
      ####### for within USA, use USGS NED DEM data ##########
      
      dem<-get_ned(template=rastergrid_extend, label="dem", res="1",force.redo=T,extraction.dir=demdir)
    }
    
    gridt<-st_transform(my_grid,crs(dem))
    demm <- crop(dem,gridt)
    grid_ff<-fasterize::fasterize(gridt,raster(demm),field="id")
    
    
    rm(gridt,dem)
    gc()
    
    ## if not too big:
    allDT2<- data.frame(terra::zonal(demm,rast(grid_ff),fun='mean'))
    colnames(allDT2)<-c('id','groundht')
    saveRDS(allDT2,paste0(demdir,"/dem.rds"))
    
    ## if DEM is too big, let's split it into smaller chunks and run the loop on the chunks:
    if (demchunk=="y"){
      {dir.create(paste0(path,"/DEM/"),mode="0777",showWarnings = F,recursive=T)
        chunk<-splitRaster(demm,nx=5,ny=5,path=paste0(path,"/DEM/")) #split into 9 tiles when nx,ny=3
        rm(demm)
        gc()
        
        chunk<-lapply(list.files(paste0(path,"/DEM/"),pattern="\\.grd$",full.names = T),raster)
        allDT<-data.frame(zone=my_grid$id)
        
        for (i in chunk){
          if (is.na(minValue(i))==T) next
          d<-crop(grid_ff,i)
          if (is.na(minValue(d))==T) next
          zonal<- data.frame(zonal(i,d,fun='mean'))
          allDT<-merge(allDT,zonal,all.x=T,by='zone')
        }  ## don't worry about warnings here!
        
        allDT$allmean<-rowMeans(allDT[,-1],na.rm=T)
        allDT2<-allDT[,c(1,ncol(allDT))]
        colnames(allDT2)<-c('id','groundht')
      }
    }
    
    my_grid_static<-merge(my_grid_static,allDT2,by="id")
    my_grid_static$rel_elev<-my_grid_static$ant_ht-my_grid_static$groundht  ## relies on dradar<-'y'
    
    rm(latlon,chunk,d,zonal,allDT,allDT2,i,grid_ff)  
  }  
  
  ## partition
  if (partit=="y"){
    
    ## customize based on the spacing you want.  For 1 km grid, use pixel=1000 and space=5 (for 5 km spacing)
    pixel<-250
    space<-20
    a <- seq(round(ext(tgrid)[1]/pixel), round(ext(tgrid)[2]/pixel), by=space)
    b <- seq(round(ext(tgrid)[3]/pixel), round(ext(tgrid)[4]/pixel), by=space)
    c <- seq(0,space-1,by=1)
    d <- seq(0,space-1,by=1)
    
    table<-NULL
    
    partition = function(xx,yy,xstep,ystep) {
      lon<-xx + xstep
      lat<-yy + ystep
      part<-1+xstep+(ystep*space)
      t<-c(lon,lat,part)
      
      table<-rbind(table,t)
    }
    
    output = apply(expand.grid(a,b,c,d), 1,
                   function(x,y,z,i) partition(x[1],x[2],x[3],x[4]))
    
    output=t(data.frame(output))
    
    ## to plot
    #output1<-as.data.frame(output)
    #coordinates(output1)<- ~V1+V2
    #gridded(output1)<-TRUE
    #rasterout<-raster(output1)
    #plot(rasterout)
    
    ## to merge with grid
    cen<-tilepoints
    cen$utme<-round(as.numeric(crds(cen)[,1])/pixel)
    cen$utmn<-round(as.numeric(crds(cen)[,2])/pixel)
    cen$id <- cen$lyr.1
    ## subset all to just id, lat and lon
    cen<-cen[,c("id","utme","utmn")]
    cen<-merge(cen,output,by.x=c("utme","utmn"),by.y=c("V1","V2"),all.x=TRUE)
    colnames(cen)[4]<-"partition"
    cen<-cen[,c("id","partition")]
    
    my_grid_static<-merge(my_grid_static,cen,by="id")
  }  
  saveRDS(my_grid_static, paste0(path,"static_RDS/",tilename,"_grid_static.rds"))  
}
#############################################################################################
## dynamic variables that change by bimonthly period or year

## distance and size of bright patches (ALAN) (not converted to terra)

if (dalan=="y"){
  
  packages <- c("sp","foreign","devtools","rgeos")
  inst <- packages %in% installed.packages()
  if (length(packages[!inst])>0) install.packages(packages[!inst])
  lapply(packages,require,character.only=TRUE)
  #install_local("/mnt/buler/Documents/Rnightlights_0.2.4.tar.gz")  ## Rnightlights package not working on server right now so VIIRSdownload==T won't work :(
  #library(Rnightlights)
  #install_local("/mnt/buler/Documents/sf_0.7-0.tar.gz")  ## need older version of sf to work with st_nearest function
  #library(sf)
  
  path<-"/mnt/buler/Documents/Research_Projects/SCCASC_2021/covariates/"
  dir.create(paste0(path,"/ALAN/"),mode="0777",showWarnings = F,recursive=T)
  setwd("C:/Users/Owner/Desktop/USGS/CASC/ALAN/") #path to Harmonized_DN_NTL_YYYY_simVIIRS.tif
  
  halan<-list.files(pattern="*\\.tif$")
  for (y in halan){
    light<-raster(y)
    
    ## reclassify light raster (if not already done in GIS)
    lightmatrix<-matrix(c(-Inf,56,NA,56,light@data@max,1),ncol=3,byrow=T) ## >=56 bright
    #prjgrid<-projectRaster(rastergrid,crs=CRS(light))  ## reproject so study area matches light data
    clight<-crop(light,rastergrid)
    light_1<-reclassify(clight, lightmatrix)
    
    writeRaster(light_1,paste0(path,"/ALAN/classified_light_56_",substr(y,19,22),".tif"),overwrite=T)}
  
  ## simple distance to bright lights
  if (dalan_simple==T) {
    
    alan<-list()
    pts<-rasterToPoints(rastergrid,spatial=T)
    for (l in list.files(paste0(path,"/alan/"),pattern="^classified*",full.names=T)){
      light_1<-raster(l)
      plight<-rasterToPolygons(light_1, fun=NULL, n=8, na.rm=TRUE, dissolve=T)
      gc()
      tlight<-spTransform(plight,crs(rastergrid))
      clight<-crop(tlight,extent(rastergrid_extend))
      ulight<-gUnaryUnion(clight, id = NULL)
      rm(plight,tlight,clight)
      gc()
      dd <-data.frame(id=pts@data[1], dalan=gDistance(ulight, pts, byid=TRUE))
      colnames(dd)<-c("id",paste0("dalan_",gsub("\\D","",basename(l))))
      alan<-append(alan,list(dd))
    }
    
    merge.all <- function(x, y) {
      merge(x, y, all=TRUE, by="id")
    }
    alan2 <- Reduce(merge.all, alan)
    
    #saveRDS(alan2,paste0(path,"alan.rds"))
    #write.dbf(alan2,"/mnt/ssd/RadarData/canada_alan.dbf")  ## if you want to write out
    #my_grid_dynamic<-merge(my_grid_dynamic,alan2,by="id")
    my_grid_dynamic<-merge(my_grid,alan2,by="id")
    rm(plight,tlight,clight,ulight,pts,dd)
  }
  
  
  ## distance using st_distance (from sf) instead of gDistance (possibly faster?)
  {
    alan<-list()
    pts<-data.frame(rasterToPoints(rastergrid,spatial=F))  ## when spatial=F, create table of lat, lon, and value
    pts<-st_as_sf(pts, crs = crs(rastergrid), coords = c("x", "y"))
    gc()
    for (l in list.files(paste0(path,"/ALAN/"),pattern="^classified*",full.names=T)){
      light_1<-raster(l)
      plight<-rasterToPolygons(light_1, fun=NULL, n=8, na.rm=TRUE, dissolve=T)
      gc()
      tlight<-spTransform(plight,crs(rastergrid))
      clight<-crop(tlight,extent(rastergrid_extend))
      ulight<-gUnaryUnion(clight, id = NULL)
      rm(plight,tlight,clight,light_1)
      gc()
      sflight<-st_as_sf(ulight)
      dd<-data.frame(id=pts$CASC_rastergrid, dalan=st_distance(sflight, pts, byid=TRUE))
      colnames(dd)<-c("id",paste0("dalan_",gsub("\\D","",basename(l))))
      alan<-append(alan,list(dd))
    }
    
    merge.all <- function(x, y) {
      merge(x, y, all=TRUE, by="id")
    }
    alan2 <- Reduce(merge.all, alan)
    
    saveRDS(alan2,paste0(path,"alan.rds"))
  }
}

## nass (not converted to terra)

if (nasscompute=="y") {
  if (nass=="y"){
    #####################################################
    ##  NASS CDL are produced annually so this step is
    ##  necessary only once/year. Download NASS data 
    ##  either with code below or manually at CropScape 
    ##  website: https://nassgeodata.gmu.edu/CropScape/
    ##  Reclassify to binary for agricultural types 
    #####################################################
    #devtools::install_github("cbw1243/CropScapeR")  
    packages <- c("CropScapeR","exactextractr","raster","terra")
    inst <- packages %in% installed.packages()
    if (length(packages[!inst])>0) install.packages(packages[!inst])
    lapply(packages,require,character.only=TRUE)
    
    dir.create(paste0(path,"/nass/"),mode="0777",showWarnings = F,recursive=T)
  }
  if (nass=="no"){
    packages <- c("CropScapeR","exactextractr","raster","terra")
    inst <- packages %in% installed.packages()
    if (length(packages[!inst])>0) install.packages(packages[!inst])
    lapply(packages,require,character.only=TRUE)
    
    dir.create(paste0(path,"/nass/"),mode="0777",showWarnings = F,recursive=T)
    # make reclassification tables for NASS data
    # grain crops (corn, sorghum, soybeans, sunflower, sweet corn, popcorn, barley, durum wheat, spring wheat, winter wheat, other small grains, Dbl crop winter wheat/soybean,
    # rye, oats, millet, speltz, canola, flaxseed, safflower, rape, mustard, alfalfa, other hay/non-alfalfa, camelina, buckwheat, 
    # dbl crop winwht/corn, dbl crop oats/corn, dbl crop winwht/sorghum, dbl crop barley/corn, dbl crop soybeans/oats, dbl crop corn/soybeans, dbl crop barley/soybeans 
    #  (values of 1, 4, 5, 6, 12, 13, 21 - 39, 225, 226, 236, 237, 240, 241, 254)
    grainmatrix<-matrix(c(-Inf,0,NA,0,1,1,1,3,0,3,6,1,6,11,0,11,13,1,13,20,0,20,39,1,39,82,0,82,83,NA,83,110,0,110,111,NA,111,224,0,224,226,1,226,235,0,
                          235,237,1,237,239,0,239,241,1,241,253,0,253,254,1),ncol=3,byrow=T)
    
    # rice (value of 3 in metadata)
    ricmatrix<-matrix(c(-Inf,0,NA,0,2,0,2,3,1,3,82,0,82,83,NA,83,110,0,110,111,NA,111,254,0),ncol=3,byrow=T)
    
    # sod/grass seed (value of 59 in metadata)
    sodmatrix<-matrix(c(-Inf,0,NA,0,58,0,58,59,1,59,82,0,82,83,NA,83,110,0,110,111,NA,111,254,0),ncol=3,byrow=T)
    
    # wetland (value of 87 and 195 in metadata)
    wtlmatrix<-matrix(c(-Inf,0,NA,0,82,0,82,83,NA,83,86,0,86,87,1,87,110,0,110,111,NA,111,194,0,194,195,1,195,254,0),ncol=3,byrow=T)
    
    # woody wetland (value of 190 in metadata)
    fwetmatrix<-matrix(c(-Inf,0,NA,0,82,0,82,83,NA,83,110,0,110,111,NA,111,189,0,189,190,1,190,254,0),ncol=3,byrow=T)
    
    # forest (value of 141-143 in metadata)
    formatrix<-matrix(c(-Inf,0,NA,0,82,0,82,83,NA,83,110,0,110,111,NA,111,140,0,140,143,1,143,254,0),ncol=3,byrow=T)
    
    # human development (value of 121 - 124 in metadata)
    devmatrix<-matrix(c(-Inf,0,NA,0,82,0,82,83,NA,83,110,0,110,111,NA,111,120,0,120,124,1,124,254,0),ncol=3,byrow=T)
    
    # shrubland (value of 152 in metadata)
    shrubmatrix<-matrix(c(-Inf,0,NA,0,82,0,82,83,NA,83,110,0,110,111,NA,111,151,0,151,152,1,152,254,0),ncol=3,byrow=T)
    
    # grassland/fallow/pasture (value of 61, 176 in metadata)
    grassmatrix<-matrix(c(-Inf,0,NA,0,60,0,60,61,1,61,82,0,82,83,NA,83,110,0,110,111,NA,111,175,0,175,176,1,176,254,0),ncol=3,byrow=T)
    
    # water (value of 83 and 111 in metadata) ## not using water because it wasn't important in models
    watmatrix<-matrix(c(-Inf,0,1,0,82,0,82,83,1,83,110,0,110,111,1,111,254,0),ncol=3,byrow=T)
 
    # loop through tiles and years and get NASS data   
    for (t in 1:length(tiles)){
      tilename<-file_path_sans_ext(basename(tiles[t]))
      tgrid<-terra::trim(rast(tiles[t]))
      #Make buffer 
      #tgrid_poly<-as.polygons(tgrid)
      #tgrid_poly<-sf::st_as_sf(tgrid_poly)
      #my_grid_p_buff<-st_buffer(tgrid_poly,2000,nQuadSegs = 5)
      #my_grid_r_buff<-rasterize(my_grid_p_buff,tgrid)
      win <- focalMat(tgrid, 1750, "circle")
      win2<-ifelse(win>0,1,0)
      #Get region of interest and split so it's small enough to be downloaded
      roi<-st_bbox(tgrid)
      xx<-(roi$xmax - roi$xmin)/2
      roi2<-FedData::split_bbox(roi,xx)
      roi2<-lapply(roi2, function(x) x[x$xmin!=x$xmax])
      roi2<-roi2[lapply(roi2,length)>0]
      for (y in years){
        for (r in 1:length(roi2)){
        NASS<-GetCDLData(aoi = roi2[[r]], year = y, type = 'b', format = "raster",
                     tol_time=600, save_path = paste0(path,"/nass/",tilename,"_bbox",r,"_",y,".tif"), readr = F)
        }

    allstates<-list.files(paste0(path,"/nass/"),pattern=glob2rx(paste0(tilename,"*",y,".tif")),full.names=T)
    ic <- sprc(lapply(allstates, rast))
    NASS <- mosaic(ic, fun="max") 
      
    # write out reclassfied rasters (only need to do this once/year!)
    #NASS<-raster(paste0(path,"/nass/",y,".tif"))
    grain_lc<-classify(NASS, grainmatrix)  ## these takes some time
    if (cwrite==T){writeRaster(grain,paste0(path,"nass/grain_",y,".tif"),overwrite=T)}
    ric_lc<-classify(NASS, ricmatrix)
    if (cwrite==T){writeRaster(ric,paste0(path,"nass/ric_",y,".tif"),overwrite=T)}
    sod_lc<-classify(NASS, sodmatrix)
    if (cwrite==T){writeRaster(sod,paste0(path,"nass/sod_",y,".tif"),overwrite=T)}
    wtl_lc<-classify(NASS, wtlmatrix)
    if (cwrite==T){writeRaster(wtl,paste0(path,"nass/wtl_",y,".tif"),overwrite=T)}
    wat_lc<-classify(NASS, watmatrix)
    if (cwrite==T){writeRaster(wat,paste0(path,"nass/wat_",y,".tif"),overwrite=T)}
    fwet_lc<-classify(NASS, fwetmatrix)
    if (cwrite==T){writeRaster(fwet,paste0(path,"nass/fwet_",y,".tif"),overwrite=T)}
    dev_lc<-classify(NASS, devmatrix)
    if (cwrite==T){writeRaster(dev,paste0(path,"nass/dev_",y,".tif"),overwrite=T)}
    fort_lc<-classify(NASS, formatrix)
    if (cwrite==T){writeRaster(fort,paste0(path,"nass/fort_",y,".tif"),overwrite=T)}
    grass_lc<-classify(NASS, grassmatrix)
    if (cwrite==T){writeRaster(grass,paste0(path,"nass/grass_",y,".tif"),overwrite=T)}
    shr_lc<-classify(NASS, shrubmatrix)
    if (cwrite==T){writeRaster(shr,paste0(path,"nass/shr_",y,".tif"),overwrite=T)}
      
#######################################################
## end of NASS downloading and reclassifying 
#######################################################
  
  # list all reclassified land covers
  ags<-rast(lapply(ls(pattern=paste0("_lc$")), get))
  names(ags)<-gsub("_lc","",ls(pattern=paste0("_lc$")))    
  
  # compute proportion of land cover within grid cells and within surrounding landscape
  ags<-terra::project(ags, tgrid)
  #cov<-c(tgrid,ags)
  ## extract values to grid_raster zones (ids) and make one table with raster values for each id in grid_raster
  allDT<- data.table(values(ags),id=values(tgrid))
  allDT<-allDT[!is.na(allDT$id.id),]
  names(allDT)<-paste(names(allDT),y,sep="_")
  names(allDT)[grepl("^id*",names(allDT))]<-"id"
  saveRDS(allDT,paste0(path, "dynamic_RDS/nass_",tilename,"_",y,".rds"))
  r_window<-focal(ags, w=win2, fun=mean,na.rm=T)  ## can also include pad=T?
  ag_buf<- data.table(values(r_window), id=values(tgrid))
  ag_buf<-ag_buf[!is.na(ag_buf$id),]
  colnames(ag_buf)<-paste("land_2km",colnames(ag_buf),y,sep ="_")
  names(ag_buf)[grepl("*id_*",names(ag_buf))]<-"id"
  saveRDS(ag_buf,paste0(path, "dynamic_RDS/nass_2km_",tilename,"_",y,".rds"))
  rm(cov,ags,NASS,r_window,ag_buf)
  gc()
  }
  }
  }
}

## soil wetness (terra compatible)

if (wetness=="y"){ 
  ## This script downloads MODIS data for specified dates and runs tasseled cap ##
  ## transformation to compute wetness, greeness, and brightness                ##
  ################################################################################
  packages <- c("modisfast","RStoolbox","lubridate","terra")
  inst <- packages %in% installed.packages()
  if (length(packages[!inst])>0) install.packages(packages[!inst])
  lapply(packages,require,character.only=TRUE)
  
  # Login to EOSDIS Earthdata with username and password.
  # To create an account go to : https://urs.earthdata.nasa.gov/.
  log <- mf_login(credentials = c(user,pass))
  ### Get the URLs to download the following datasets :
  # MODIS Reflectance (MCD43A4.061) (collection)
  # 250m 16 days NDVI (variables)
  # over 250m grid region of interest (roi)
  # for the time frame specified at top of code (time_range)
  ngrid<-terra::project(rastergrid,"EPSG:4326")
  roi<-st_as_sf(st_as_sfc(st_bbox(ngrid), crs=4326))
  roi$id<-"roi"
  wet.path<-paste0(path,"/wetness/")
  dir.create(wet.path,mode="0777",showWarnings = F,recursive=T)
  
  for (y in years){
    for (m in months){
      start<-paste0(y,"/",m,"/01")
      bimonth1<-paste0(y,"/",m,"/",sprintf("%02d",round(days_in_month(as.Date(start))/4)))
      bimonth2<-paste0(y,"/",m,"/",sprintf("%02d",round(days_in_month(as.Date(start))/2)+round(days_in_month(as.Date(start))/4)))
      for (b in c(bimonth1,bimonth2)){
        sdate<-b
        edate<-b
        time_range <- as.Date(c(sdate,edate))
        (urls_mcd43a4 <- mf_get_url(
          collection = productwet,
          variables = c("Nadir_Reflectance_Band1","Nadir_Reflectance_Band2","Nadir_Reflectance_Band3","Nadir_Reflectance_Band4",
                        "Nadir_Reflectance_Band5","Nadir_Reflectance_Band6","Nadir_Reflectance_Band7"),
          roi = roi,
          time_range = time_range
        ))
        ## Download the data :
        res_dl <- mf_download_data(urls_mcd43a4,path=wet.path)
      }
    }}
    ## Import as terra::SpatRast
    #  modis_ts <- mf_import_data(dirname(res_dl$destfile[1]), collection = productwet)
        
  ## mosaic files together for each date
  tfiles<-list.files(wet.path,pattern="\\.nc4$",recursive = T,full.names=T)
  ss2<-list()
  for (i in unique(substr(basename(tfiles),13,19))){
    for(t in tfiles[grep(i,substr(basename(tfiles),13,19))]){
      ss1<-mf_import_data(dirname(t),collection=productwet)
      crs(ss1) <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
      ss2<-c(ss2,ss1)
    }
    # scale factor not needed when read in by rast with raw=F (default)
    tiflist<-sprc(ss2)
    mos<-terra::mosaic(tiflist,fun='mean')
    dir.create(paste0(wet.path,"/tifs/"),showWarnings=F)
    writeRaster(mos,paste0(wet.path,"/tifs/",productwet,"_",i,".tif"),overwrite=T)
  }
        
  ##Returns a RasterBrick with the thee bands: brightness, greenness, and (soil) wetness.
  dir.create(paste0(wet.path,"/tc"),showWarnings = F)
  yes<-list.files(paste0(wet.path,"/tifs/"),pattern="\\.tif$",full.names=T)
  for (s in yes){
    one<-rast(s)
    st<-tasseledCap(one,"MODIS")  
    names(st)<-c("brightness","greenness","wetness")
    wetout<-st[[3]]
    for (k in 1:20){
      wetout<-focal(wetout,w=matrix(1,3,3),fun=na.omit(mean),pad=T,NAonly=T,na.rm=T)
    }
    setwd(paste0(wet.path,"/tc"))
    uu<-as.numeric(substr(basename(s),17,19))
    if(uu > 060 & uu < 073) {out<-"eMar"}
    if(uu > 073 & uu < 090) {out<-"lMar"}
    if(uu > 090 & uu < 104) {out<-"eApr"}
    if(uu > 104 & uu < 120) {out<-"lApr"}
    if(uu > 120 & uu < 134) {out<-"eMay"}
    if(uu > 134 & uu < 150) {out<-"lMay"}
    if(uu > 244 & uu < 256) {out<-"eSep"}
    if(uu > 256 & uu < 273) {out<-"lSep"}
    if(uu > 273 & uu < 287) {out<-"eOct"}
    if(uu > 287 & uu < 304) {out<-"lOct"}
    if(uu > 304 & uu < 319) {out<-"eNov"}
    if(uu > 320 & uu < 334) {out<-"lNov"}
    if(uu > 334 & uu < 349) {out<-"eDec"}
    if(uu > 349 & uu < 365) {out<-"lDec"}
    if(uu > 001 & uu < 015) {out<-"eJan"}
    if(uu > 015 & uu < 031) {out<-"lJan"}
    if(uu > 031 & uu < 046) {out<-"eFeb"}
    if(uu > 046 & uu < 059) {out<-"lFeb"}
    if(uu > 059 & uu < 074) {out<-"eMar"}
    if(uu > 074 & uu < 090) {out<-"lMar"}
    writeRaster(wetout, filename=paste0("wet_",out,"_",substr(basename(s),13,16),".tif"), overwrite=TRUE)
  }
  rm(wetout,st,yes)
  
  ## do zonal stats and add to grid
  # list wetness raster files
  wet<- rast(list.files(paste0(wet.path,"/tc"), pattern="^wet.*tif$", recursive=F, full.names=T))
  names(wet)<-list.files(paste0(wet.path,"/tc"),pattern="^wet.*tif$")
  
  for (t in 1:length(tiles)){
    tilename<-file_path_sans_ext(basename(tiles[t]))
    tgrid<-terra::trim(rast(tiles[t]))
    names(tgrid)<-"id"
    tilepoints<-terra::as.points(tgrid)
    nowlist<-as.data.frame(tilepoints)
    p_tilepoints<-project(tilepoints,wet[[1]])
    extracted_values <- terra::extract(wet, p_tilepoints)
    extracted_values <- subset(extracted_values, select = -c(ID))
    nowlist<-cbind(nowlist,extracted_values)
    saveRDS(nowlist,paste0(path, "dynamic_RDS/wetness_",tilename,".rds"))
    rm(nowlist,p_tilepoints,extracted_values,tgrid,tilename,tilepoints)
    gc()
  }
}

## snow (terra compatible)

if (snow=="y"){ 
  ### Downloading and processing of Interactive Multisensor Snow and Ice Mapping System (IMS) Daily Northern Hemisphere Snow and Ice Analysis at 1 km
  ### https://nsidc.org/data/g02156/versions/1/documentation#geotiff
  ### Written by Jeff Buler 08/12/2022
  
  packages <- c("R.utils","exactextractr","terra","meteo")
  inst <- packages %in% installed.packages()
  if (length(packages[!inst])>0) install.packages(packages[!inst])
  lapply(packages,require,character.only=TRUE)
  
  # disable writing xml associated with rasters
  rgdal::setCPLConfigOption("GDAL_PAM_ENABLED", "FALSE")
  
  # Path where snow data will be stored
  dir.create(paste0(path,"snow"))
  snowpath<-paste0(path,"snow")
  setwd(snowpath)
  #years<-seq(from = 2019, to = 2022, by = 1) #Note that 1km data don't exist before 2015 - 4km data from 2006 through 2014
  #my_grid_r<-st_transform(my_grid,crs=("+proj=stere +lat_0=90 +lat_ts=60 +lon_0=-80 +x_0=0 +y_0=0 +a=6378137 +rf=291.505347349177 +units=m +no_defs"))
  #my_grid_r<-st_transform(my_grid,crs=("EPSG:32418"))
  praster<-project(rastergrid,"+proj=stere +lat_0=90 +lat_ts=60 +lon_0=-80 +x_0=0 +y_0=0 +a=6378137 +rf=291.505347349177 +units=m +no_defs")
  ext<-ext(praster) # extent of study area
  
  for (y in years){
    imp_num<-list(eOct=c(274,288),lOct=c(289,304),eNov=c(305,319),lNov=c(320,334),eDec=c(335,349),lDec=c(350,365),eJan=c(1,15), lJan=c(16,31),eFeb=c(32,46),lFeb=c(47,59),eMar=c(60,74),lMar=c(75,90))
    if (y==first(years)){imp_num<-list(eOct=c(274,288),lOct=c(289,304),eNov=c(305,319),lNov=c(320,334),eDec=c(335,349),lDec=c(350,365))}
    if (y==last(years)){imp_num<-list(eJan=c(1,15), lJan=c(16,31),eFeb=c(32,46),lFeb=c(47,59),eMar=c(60,74),lMar=c(75,90))}
    
    for (p in 1:length(imp_num)){
      startd<-imp_num[[p]][1]
      endd<-imp_num[[p]][2]
      seq<-seq(from = startd,to = endd,by = 1)
      tfiles<-c() #empty list for tif filenames
      
      for(h in 1:length(seq)){
        skip <- FALSE
        d <- seq[h]
        filename<- paste0("ims", y, sprintf("%03d", d), "_1km_GIS_v1.3.tif.gz")  
        rawdata <- paste0("ftp://sidads.colorado.edu/pub/DATASETS/NOAA/G02156/GIS/1km/",y, "/", filename) 
        destfile <- paste0(snowpath, "/", filename)
        tryCatch({
          if (!file.exists(filename)) {download.file(rawdata, destfile = destfile, method="libcurl")}
        },
        error = function (e) {
          cat("ERROR :",conditionMessage(e), "\n")
          skip <-TRUE
        })
        if(skip) {next}
        if (file.exists(filename)) {tfiles<-rbind(tfiles,filename)}
      } #end of loop to download data for days within period
      
      sm<-rast() #empty raster stack
      
      for(l in 1:length(tfiles)){
        R.utils::gunzip(tfiles[l], remove = TRUE, skip=TRUE)
        m<-rast(tools::file_path_sans_ext(tfiles[l]))
        me<-terra::crop(m,ext)
        ma <- c(0, NA, 1, 0,  2, 0, 3,  1, 4, 1) #reclassification matrix for snow cover where 3 (ice) and 4 (snow) are considered as "snow and ice cover". Other values are 1 (water) and 2 (land).
        rclmat <- matrix(ma, ncol=2, byrow=TRUE)
        rc <- classify(me, rclmat)
        if (l==1){sm<-rc} else {sm<-c(sm,rc)} #stack days with snow or ice cover
        unlink(tools::file_path_sans_ext(tfiles[l]))
      } #end of loop to sum frequency of days with snow/ice cover
      #testfun<- function(i){sum(i > 2)/nlyr(sm)}
      snowprop <- app(sm, fun=mean) # calculate proportion of days with snow/ice cover during period
      terra::writeRaster(snowprop,filename=paste0(snowpath,"/ims","_",y,"_",names(imp_num)[p],".tif"),overwrite=T)
    } #end of period loop
  } #end of year loop
  
  # list snow raster files
  
  snowy<- rast(list.files(paste0(path,"/snow"), pattern="\\.tif$", recursive=F, full.names=T))
  names(snowy)<-tools::file_path_sans_ext(basename(list.files(paste0(path,"/snow"), pattern="\\.tif$", recursive=F, full.names=T)))
  
  for (t in 1:length(tiles)){
    tilename<-file_path_sans_ext(basename(tiles[t]))
    tgrid<-terra::trim(rast(tiles[t]))
    snowy2<-terra::project(snowy, tgrid)
    cov<-c(tgrid,snowy2)
    ## extract values to grid_raster zones (ids) and make one table with raster values for each id in grid_raster
    allDT<- data.table(values(cov))
    #names(allDT)[1]<-"id"
    allDT<-allDT[!is.na(allDT$id),]
    saveRDS(allDT,paste0(path, "dynamic_RDS/snow_",tilename,".rds"))
    rm(cov,allDT,tilename,tgrid)
    gc()
  }
  }

## prism

if (prism=="y"){
  
  {
    ## initial packages to install
    packages <- c("RCurl","exactextractr","stringr","Hmisc")
    inst <- packages %in% installed.packages()
    if (length(packages[!inst])>0) install.packages(packages[!inst])
    lapply(packages,require,character.only=TRUE)
  }
  # disable writing xml associated with rasters
  rgdal::setCPLConfigOption("GDAL_PAM_ENABLED", "FALSE")
  
  prism.path = paste0(path,"/prism_archive")
  dir.create(prism.path, showWarnings = F)
  setwd(prism.path)
  
  ## monthly
  #dir.create(paste0(prism.path,"/monthly/"))
  #setwd(paste0(prism.path,"/monthly/"))
  #for (s in as.numeric(c(1:3))){
  #  url2<-NULL
  #  for (pr in years){
  #    url<- paste0("ftp://prism.nacse.org/monthly/ppt/",pr,"/")
  #    if (s==2){url<-gsub("ppt","tmax",url)} ## to grab tmax data
  #    if (s==3){url<-gsub("ppt","tmean",url)} ## to grab tmean data
  #    filenames<-unlist(strsplit(getURL(url, dirlistonly=T),"['\r\n']")) # can be a little glitchy; keep trying!
  #    files<-grep(paste0(months,"_bil.zip$",collapse="|"),filenames,value=T)
  #    url<-paste0(url,files,sep="")
  #    url2<-c(url2, url)}
  
  #    setwd(paste0(prism.path))
  #    for (u in url2){
  #    if (!file.exists(basename(u)))
  #    download.file(u,basename(u))}
  #}
  
  ## daily for bimonthly periods
  dir.create(paste0(prism.path,"/daily/"))
  setwd(paste0(prism.path,"/daily/"))
  for (y in years){
    months<-c(01,02,03,10,11,12)
    if (y==first(years)){months<-c(10,11,12)}
    if (y==last(years)){months<-c(01,02,03)}
    for (m in months){
      sdate<-paste0("01/",m,"/",y)
      mdate<-paste0("15/",m,"/",y)
      edate<-paste0(monthDays(as.Date(sdate,format="%d/%m/%Y")),"/",m,"/",y)
      dates1<-gsub("-","",as.character(seq(as.Date(sdate,format="%d/%m/%Y"),as.Date(mdate,format="%d/%m/%Y"),"day")))  ## may need to change class depending on R version
      dates2<-gsub("-","",as.character(seq(as.Date(mdate,format="%d/%m/%Y"),as.Date(edate,format="%d/%m/%Y"),"day")))  ## may need to change class depending on R version
      
      for (d in list(dates1,dates2)){    
        for (s in as.numeric(c(1:3))){
          url2<-NULL
          pr<-unique(substr(d,1,4))
          url<- paste0("ftp://prism.nacse.org/daily/ppt/",pr,"/")
          if (s==2){url<-gsub("ppt","tmax",url)} ## to grab tmax data
          if (s==3){url<-gsub("ppt","tmean",url)} ## to grab tmean data
          filenames<-unlist(strsplit(getURL(url, dirlistonly=T),"['\r\n']")) # can be a little glitchy; keep trying!
          files<-grep(paste0(d,"_bil.zip$",collapse="|"),filenames,value=T)
          url<-paste0(url,files,sep="")
          url2<-c(url2, url)
          
          setwd(paste0(prism.path,"/daily/"))
          for (u in url2){
            if (!file.exists(basename(u)))
              download.file(u,basename(u))}
          
          ## get bimonthly means for each year 
          prismfiles<-paste0(prism.path,"/daily/",basename(url2))  
          for (p in 1:length(prismfiles)){
            zipped_stuff <- grep('\\.hdr$|\\.bil$|\\.prj$', unzip(prismfiles[p], list=TRUE)$Name, ignore.case=TRUE, value=TRUE)
            unzip(prismfiles[p], files=zipped_stuff)}
          
          dst<-rast(list.files(paste0(prism.path,"/daily/"), pattern=glob2rx("*_bil.bil"), recursive=T, full.names=T))  
          dmean<-mean(dst)  
          if (substr(d[1],7,8)=="01") {pp<-"e"} else {pp<-"l"}
          if (s==1) {dname<-paste0("ppt_",y,"_",pp,month.abb[as.numeric(substr(d[1],5,6))])}
          if (s==2) {dname<-paste0("tmax_",y,"_",pp,month.abb[as.numeric(substr(d[1],5,6))])}
          if (s==3) {dname<-paste0("tmn_",y,"_",pp,month.abb[as.numeric(substr(d[1],5,6))])}
          writeRaster(dmean,paste0(prism.path,"/daily/",dname,".tif"),overwrite=T)
          gc()
          
          junk <- list.files(paste0(prism.path,"/daily/"), pattern="*bil$|*hdr$|*prj")
          junk1 <- list.files(paste0(prism.path,"/daily/"), pattern="*\\.zip$")
          file.remove(junk,junk1)
        }  
      }
    }
  }  
  
  # list PRISM (precip, tmax and tmin) raster files
  precip<- rast(list.files(paste0(path,"/prism_archive/daily/"), pattern="^ppt*", full.names=T))
  names(precip)<-tools::file_path_sans_ext(basename(list.files(paste0(path,"/prism_archive/daily/"), pattern="^ppt*", full.names=T)))
  
  tempmax<- rast(list.files(paste0(path,"/prism_archive/daily/"), pattern="^tmax*", full.names=T))
  names(tempmax)<-tools::file_path_sans_ext(basename(list.files(paste0(path,"/prism_archive/daily/"), pattern="^tmax*", full.names=T)))
  
  tempmean<- rast(list.files(paste0(path,"/prism_archive/daily/"), pattern="^tmn_*", full.names=T))
  names(tempmean)<-tools::file_path_sans_ext(basename(list.files(paste0(path,"/prism_archive/daily/"), pattern="^tmn_*", full.names=T)))
  
  for (t in 1:length(tiles)){
    tilename<-file_path_sans_ext(basename(tiles[t]))
    tgrid<-terra::trim(rast(tiles[t]))
    for (p in c("precip","tempmax","tempmean")){
      #one<-NULL
      #for (n in 1:nlyr(tempmean)){
      #  dot<-terra::project(tempmean[[n]],tgrid)
      #  one<-rast(one,dot)
      #}
    one<-terra::project(get(p), tgrid, use_gdal=T, by_util=T)
    cov<-c(tgrid,one)
    ## extract values to grid_raster zones (ids) and make one table with raster values for each id in grid_raster
    allDT<- data.table(values(cov))
    #names(allDT)[1]<-"id"
    allDT<-allDT[!is.na(allDT$id),]
    saveRDS(allDT,paste0(path, "dynamic_RDS/prism_",p,"_",tilename,".rds"))
    rm(cov,one,allDT)
    gc()
    }
    rm(tgrid,tilename)
  }
}

## NDVI
if (ndvi=="y"){
    ### download NDVI data 
  
    packages <- c("modisfast","Hmisc")
    inst <- packages %in% installed.packages()
    if (length(packages[!inst])>0) install.packages(packages[!inst])
    lapply(packages,require,character.only=TRUE)
    
    ndvi.path = paste0(path,"/ndvi_archive")
    dir.create(ndvi.path, showWarnings = F)
    setwd(ndvi.path)
    
    # Login to EOSDIS Earthdata with username and password.
    # To create an account go to : https://urs.earthdata.nasa.gov/.
    log <- mf_login(credentials = c(user,pass))
    ### Get the URLs to download the following datasets :
    # MODIS Reflectance (MYD13Q1.061) (collection)
    # 250m 16 days NDVI (variables)
    # over 250m grid region of interest (roi)
    # for the time frame specified at top of code (time_range)
    ngrid<-terra::project(rastergrid,"EPSG:4326")
    roi<-st_as_sf(st_as_sfc(st_bbox(ngrid), crs=4326))
    roi$id<-"roi"
    
    if (ndvidloop=="n"){
      ## adjust to dates of interest
      time_range = as.Date(c(sdate,edate))
      (urls_myd13q1 <- mf_get_url(
        collection = product,
        variables = c("_250m_16_days_NDVI"),
        roi = roi,
        time_range = time_range
      ))
      ## Download the data :
      res_dl <- mf_download_data(urls_myd13q1,path=ndvi.path)
    }
    
    if (ndvidloop=="y"){
      for (y in years){
        newmonths<-c(01,02,03,10,11,12)
        if (y==first(years)){newmonths<-c(10,11,12)}
        if (y==last(years)){newmonths<-c(01,02,03)}
        
        for (m in newmonths){
          sdate<-paste0(y,"/",m,"/01")
          edate<-paste0(y,"/",m,"/",Hmisc::monthDays(as.Date(sdate,format="%Y/%m/%d")))
          time_range <- as.Date(c(sdate,edate))
          (urls_myd13q1 <- mf_get_url(
            collection = product,
            variables = c("_250m_16_days_NDVI"),
            roi = roi,
            time_range = time_range,
            single_netcdf=FALSE
          ))
          ## Download the data :
          res_dl <- mf_download_data(urls_myd13q1,path=ndvi.path)
        }}
    }  
    ## Import as terra::SpatRast
    #  modis_ts <- mf_import_data(dirname(res_dl$destfile[1]), collection = product)
    
    ## mosaic files together for each date
    tfiles <- list.files(ndvi.path, pattern = "\\.nc4$", recursive = TRUE, full.names = TRUE)
    yy <- unique(substr(basename(tfiles), 13, 19))
    gridt <- project(rastergrid, "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs")
    
    for (i in seq_along(yy)) {
      ss2 <- list()
      for (t in tfiles[grep(yy[i], substr(basename(tfiles), 13, 19))]) {
        ss1 <- terra::rast(t, drivers = "NETCDF")
        crs(ss1) <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
        ss2 <- append(ss2, list(ss1)) 
      }
      mos <- do.call(terra::merge, ss2)
     }  for (k in 1:10){
        mos<-raster::focal(mos,w=matrix(1,3,3),fun=na.omit(mean),pad=T,NAonly=T,na.rm=T)
      }  
      #writeRaster(mos,paste0(path,"/ndvi_",substr(basename(t),13,19),".tif"),overwrite=T)
      gc()
    
    # write out bimonthly rasters
      uu<-as.numeric(substr(basename(t),17,19))
      if(uu > 060 & uu < 073) {out<-"eMar"}
      if(uu > 073 & uu < 090) {out<-"lMar"}
      if(uu > 090 & uu < 104) {out<-"eApr"}
      if(uu > 104 & uu < 120) {out<-"lApr"}
      if(uu > 120 & uu < 134) {out<-"eMay"}
      if(uu > 134 & uu < 150) {out<-"lMay"}
      if(uu > 244 & uu < 256) {out<-"eSep"}
      if(uu > 256 & uu < 273) {out<-"lSep"}
      if(uu > 273 & uu < 287) {out<-"eOct"}
      if(uu > 287 & uu < 304) {out<-"lOct"}
      if(uu > 304 & uu < 319) {out<-"eNov"}
      if(uu > 320 & uu < 334) {out<-"lNov"}
      if(uu > 334 & uu < 349) {out<-"eDec"}
      if(uu > 349 & uu < 365) {out<-"lDec"}
      if(uu > 001 & uu < 015) {out<-"eJan"}
      if(uu > 015 & uu < 031) {out<-"lJan"}
      if(uu > 031 & uu < 046) {out<-"eFeb"}
      if(uu > 046 & uu < 059) {out<-"lFeb"}
      if(uu > 059 & uu < 074) {out<-"eMar"}
      if(uu > 074 & uu < 090) {out<-"lMar"}
      writeRaster(mos,paste0(path,"/ndvi_",substr(basename(t),13,16),"_",out,".tif"),overwrite=T)
      }
   
    # list NDVI raster files
    ndvis<- rast(list.files(dirname(ndvi.path), pattern="^ndvi.*tif$", recursive=F, full.names=T))
    names(ndvis)<-list.files(dirname(ndvi.path),pattern="^ndvi.*tif$")
    
    for (t in 1:length(tiles)){
      tilename<-file_path_sans_ext(basename(tiles[t]))
      tgrid<-terra::trim(rast(tiles[t]))
      tilepoints<-terra::as.points(tgrid)
      nowlist<-as.data.frame(tilepoints)
      p_tilepoints<-project(tilepoints,ndvis[[1]])
      extracted_values <- terra::extract(ndvis, p_tilepoints)
      extracted_values <- subset(extracted_values, select = -c(ID))
      nowlist<-cbind(nowlist,extracted_values)
      saveRDS(nowlist,paste0(path, "dynamic_RDS/ndvi_",tilename,".rds"))
      rm(nowlist,p_tilepoints,extracted_values,tgrid,tilename,tilepoints)
      gc()
    }
  } 
  
## here you can write out static and dynamic covariates in RDS format 
## due to large size files, the code is now set to write out RDS files for each dynamic variable
#saveRDS(st_set_geometry(my_grid_static,NULL),paste0(path,"my_grid_static.rds"))
#saveRDS(my_grid_dynamic,paste0(path,"my_grid_dynamic.rds"))

##################################################################
# STEP 4. Intersect bimonthly radar data with modeling grid and  #
# calculate weighted means                                       #
##################################################################
{
  # install necessary packages
  packages <- c("data.table","units","foreign")
  inst <- packages %in% installed.packages()
  if (length(packages[!inst])>0) install.packages(packages[!inst])
  lapply(packages,require,character.only=TRUE)
  
  if (season == 'Fall') {period<-c('l_aug','e_sep','l_sep','e_oct','l_oct','e_nov')}
  if (season == 'Spring') {period<-c('e_mar','l_mar','e_apr','l_apr','e_may','l_may','e_jun')}
  #if (season == 'Winter'){ period<-c('eOct','lOct','eNov','lNov','eDec','lDec','eJan', 'lJan','eFeb','lFeb','eMar','lMar')}
  if (season == 'Winter'){ period<-c('eNov','lNov','eDec','lDec','eJan', 'lJan','eFeb','lFeb','eMar',"lMar"); periodbyyear<-c("eDec19","eDec22","eDec20","eDec21","eFeb20","eFeb23","eFeb21","eFeb22","eJan20","eJan23","eJan21","eJan22","eMar20","eMar23","eMar21","eMar22","eNov19","eNov22","eNov20","eNov21","lDec19","lDec22","lDec20","lDec21","lFeb20","lFeb23","lFeb21","lFeb22","lJan20","lJan23","lJan21","lJan22","lNov19","lNov22","lNov20","lNov21","lMar20","lMar21","lMar22","lMar23")}
  
  #period<-c("spring","autumn")
  ## function for no match
  '%!in%' <- function(x,y)!('%in%'(x,y))
  
  if (intersectTF==FALSE){
    ##Intersect all basegrids with the 1km grid first
    radars<-radars[substr(radars,1,1)=="K"|substr(radars,1,1)=="L"|substr(radars,1,1)=="M"]
    radars<-radars[c(35,39,40,42:55)]
    dir.create(interpath,mode="0777",showWarnings = F)
    for (r in radars){
      rr<-list.files(radarpath,pattern="\\.shp$",full.names = T)
      base<-vect(rr[grep(r, rr)])
      base<-terra::project(base,crs(rastergrid))
      names(base)<-tolower(names(base))
      names(base)[names(base)=="id"] <- "base_id"
      crast<-crop(rastergrid,ext(base))
      polyr<-as.polygons(crast)
      polyr<-terra::project(polyr,rastergrid)
      #base<-st_transform(base,st_crs(rastergrid))
      base<-base[,!grepl("^lc",names(base))]
      base<-base[,!grepl("^nlcd",names(base))]
      inter<-terra::intersect(polyr,base)
      inter$inter_ha<-terra::expanse(inter, unit="ha")
      names(inter)[names(inter)=="id"] <- "grid_id"
      writeVector(inter, paste0(interpath,r,"_intersect.shp"),overwrite=T)
    }
   
     }  
  
  ##read in all reflectivity summaries, for example these are for late spring but you use what periods you are using
  radars<-radars[substr(radars,1,1)=="L"|substr(radars,1,1)=="M"|substr(radars,1,1)=="N"
                 |substr(radars,1,1)=="O"|substr(radars,1,1)=="P"|substr(radars,1,1)=="Q"
                 |substr(radars,1,1)=="R"|substr(radars,1,1)=="S"|substr(radars,1,1)=="T"
                 |substr(radars,1,1)=="U"|substr(radars,1,1)=="V"|substr(radars,1,1)=="W"
                 |substr(radars,1,1)=="X"|substr(radars,1,1)=="Y"|substr(radars,1,1)=="Z"]
  for (r in radars){
    
    setwd(interpath)
    
    ## these are listing files for all the basegrid intersects (put in a folder together)
    intersect <- read.dbf(list.files(pattern = glob2rx(paste0(r, "*.dbf")))) 
    #tryCatch(colnames(intersect)[grep("id_1|ID", colnames(intersect))]<-"Id")
    colnames(intersect)<-tolower(colnames(intersect))
    if ('l_clutter' %in% names(intersect)){intersect$clutter<-intersect$l_clutter}
    if ('watrflt' %in% names(intersect)){intersect$watrflt<-intersect$waterfilt}
    
    setwd(paste0(basepath,"/RadarData/",r,"/summary/"))
    sumlist<-list.files(pattern = "*.dbf")
    
    sumfiles <- lapply(sumlist, read.dbf)
    #if (season=="Spring"){names(sumfiles) <- substr(sumlist, 13, 23)}  ## change names
    #if (season=="Fall"){names(sumfiles) <- substr(sumlist, 13, 21)}
    if (season == 'Winter'){names(sumfiles) <- substr(sumlist, 13, 18)}
    
    ##filter only columns you need 
    sumfiles <- lapply(sumfiles, 
                       subset, 
                       select = c("id", "MEAN", "sampdays"))
    
    ##merge reflectivity summaries to intersected basegrids and filter
    
    l <- lapply(sumfiles,
                function(df) {
                  df <- merge(df,intersect,by.x = "id", by.y="base_id",all.y = T)
                  df <- subset(df,df$clutter == 0 & df$range > 7500 & df$MEAN < 10000)
                  df <- df[, c("id", "grid_id", "MEAN","sampdays", "inter_ha", "clutter")]
                  return(df)
                }
    )
    
    
    if (length(sumlist)>0){
      for (i in 1:length(sumfiles)){
        assign(paste0(names(sumfiles[i])), l[[i]])
      } 
    }  
    
    ##calculate area weighted means for your variables being sure to use the ID and hectares variable for the intersected polygons
    if (length(sumlist)>0){
      for (w in 1:length(l)){
        allmean<-by(l[w], l[[w]][2], function(x) weighted.mean(x[,3], x[,5])) ##for mean  
        id<-as.numeric(dimnames(allmean)[[1]])
        allref<-cbind(allmean,id)
        colnames(allref)<-c(paste0("mean_",names(l[w])),"id")
        assign(names(l[w]),as.data.frame(allref))
      }
    }
    
    ## add dummy columns for missing years (if applicable)
    #if (season=="Spring"){miss<-c(2008:2015,2018:2019)%!in%substr(sumlist,20,23); add<-substr(c(2008:2015,2018:2019)[miss],1,4)}
    #if (season=="Fall"){miss<-c(2008:2015,2018:2019)%!in%substr(sumlist,18,21); add<-substr(c(2008:2015,2018:2019)[miss],1,4)}
    if (season=="Winter"){miss<-periodbyyear%!in%substr(sumlist,13,18); add<-substr(periodbyyear[miss],1,6)}
    
    if (length(add>0)) {for (a in 1:length(add)){
      assign(add[a],setNames(data.frame(matrix(ncol=2,nrow=0)),
                             c(paste0("mean_",add[a]),"id")))}}
    ## make list of weighted mean dataframes    
    nowlist<-lapply(ls(pattern=paste0("^",periodbyyear,collapse = "|")), function(x) get(x))
    merge.all <- function(x, y) {
      merge(x, y, all=TRUE, by="id")
    }
    zref <- Reduce(merge.all, nowlist)
    
    assign(paste0(r,"_",season),zref)
    
    #remove extra files
    rm(list=ls(pattern=paste0("^",periodbyyear,collapse = "|")))
    rm(nowlist)
    rm(sumfiles)
    rm(intersect)
    rm(l)
    rm(zref)
    rm(allref)
    gc()
    
  } ## end r loop    
  
  rlist <- lapply(ls(pattern = paste0("*_",season)), get)    
  allr<- do.call("rbind", rlist)  ## this takes awhile
  
  setwd(path)   
  
  saveRDS(allr,paste0("allgrid_VIR_",season,"_Atlantic.rds"))  ## if you want to write out rds files for each period
  
  refall<-data.table::melt(setDT(allr),measure.vars=patterns("mean"),
                           variable.name = "period", value.name="mean_VIR",id.vars="id")
  refall$year<-as.numeric(paste0("20",substr(refall$period,10,11)))
  refall$period<-substr(refall$period,6,9)
  refall<-refall[complete.cases(refall),]  
  saveRDS(refall,paste0("allgrid_VIR_melt_",season,"_Atlantic.rds"))  # write out melted dataframe of VIR
  rm(rlist, allr, refall)
  gc()
}
#refall<-readRDS(paste0("allgrid_VIR_melt_",season,".rds"))
#allr<-readRDS(paste0("allgrid_VIR_",season,".rds"))
##################################################################
# STEP 5. Merge and melt data into long format and write out to  #
# RDS file used for modeling bimonthly predictions               #
##################################################################
{
  #clean it up
  rm(list = setdiff(ls(),c("path","tiles","season","project","years","oldtiles")))
  gc()
  library(tidyverse)
  library(tools)
  library(sf)
  library(FedData)
  library(data.table)
  library(terra)
  #if (season == 'Fall') {period<-c('l_aug','e_sep','l_sep','e_oct','l_oct','e_nov')}
  #if (season == 'Spring') {period<-c('e_mar','l_mar','e_apr','l_apr','e_may','l_may','e_jun')}
  if (season == 'Winter'){ months<-c("Nov","Dec","Jan","Feb","Mar")}
  
  # list of biomonthy covariates
  blist<-c("ppt","tmn","ims","ndvi","wet")
  # list of annual covariates
  alist<-c("grain","ric","wat","wtl","fwet","dev","fort","grass","shr")
  llist<-c("land_2km_grain","land_2km_ric","land_2km_wat","land_2km_wtl","land_2km_fwet","land_2km_dev","land_2km_fort","land_2km_grass","land_2km_shr")
  ## read in dynamic covariate files 
  setwd(paste0(path,"dynamic_RDS"))
  # faster way of mashing rds files together
  for (t in 1:length(oldtiles)){
    tilename<-file_path_sans_ext(basename(oldtiles[t]))
    tgrid<-terra::trim(rast(oldtiles[t]))
    dfiles<-list.files(pattern=tilename)
    dfiles <- dfiles[!grepl("_[0-9]+_[0-9]{4}\\.rds$", dfiles)] # filter out newer tiles
    
  # for big tiles (split them)
  if (file.info(paste0(dirname(path),"/grid_tiles_old/",tilename,".tif"))$size>20000000){
      roi<-st_bbox(tgrid)
      xx<-(roi$xmax - roi$xmin)/2
      roi2<-FedData::split_bbox(roi,xx)
      roi2<-lapply(roi2, function(x) x[x$xmin!=x$xmax])
      roi2<-roi2[lapply(roi2,length)>0]
    
    for (r in 1:length(roi2)){
      ext1<-st_bbox(roi2[[r]])
      cgrid<-crop(tgrid,ext1)
      vv<-as.vector(na.omit(values(cgrid)))
      rm(roi,xx,ext1,cgrid)
      gc()
      
      dynamicd<-list()
      for (dd in 1:length(dfiles)){
        one<-as.data.frame(readRDS(dfiles[dd]))
        #if (dd==1){id<-one$id}
        one<-one[grepl(c("id|2019|2020|2021|2022"), colnames(one))]
        one<-one[match(vv, one$id), ]
        dynamicd[[dd]]<-one
      }
      gc()
      dynamicd<-do.call(cbind,dynamicd)
      id<-dynamicd$id
      # keep one "id" 
      grepvector<-!grepl("id", names(dynamicd))
      index_to_change <- which(grepvector == FALSE)[1]  
      grepvector[index_to_change] <- TRUE
      dynamicd<-dynamicd[grepvector]
      rm(one,grepvector,index_to_change)
      gc()
      #saveRDS(dynamicd,paste0(path,"dynamicd_",r,".rds"))
      
    for (m in months){
        pdynamic<-dynamicd[,grepl(c(paste0("e",m,"|l",m,"|id")), colnames(dynamicd))]
        #pdynamic<-as.data.frame(pdynamic)
        ## melt bimonthly data
        period<-c(paste0("e",m),paste0("l",m))
        nostatic<-CJ(id, as.numeric(years), period)
        names(nostatic)<-c("id","year","period")
        for (b in blist){
          bdynamic<-pdynamic[,grepl(paste0("id|",b), colnames(pdynamic))]
          #pdynamic<-pdynamic[,grepl(c(paste0("e",m,"|l",m)), colnames(pdynamic))]
          #bdynamic<-cbind(id,bdynamic)
          ref<-data.table::melt(setDT(bdynamic), id.vars="id")
          ref$variable<-as.character(ref$variable)
          ref[, c('variable','year','period') := as.list(strsplit(variable, "*\\_")[[1]]), by=variable ]
          ref$year<-as.numeric(ref$year)
          #ref$year<-as.numeric(sapply(strsplit(ref$variable, "_"), "[", 3))
          #ref$period<-sapply(strsplit(ref$variable, "_"), "[", 2)
          if (b=="ndvi"){ref$period<-gsub(".tif","",ref$period)}
          names(ref)[3]<-b
          ref<-ref[,c(1,3:5)]
          gc()
          ref<-ref %>% distinct(id, year, period, .keep_all = TRUE)
          nostatic<-merge(nostatic,ref,by=c("id","year","period"),all.x=T)
          gc()
        }
        
        nostatic<-nostatic[complete.cases(nostatic),]
        nostatic$period<-as.factor(nostatic$period)
        #rm(list=ls()[! ls() %in% c("nostatic","season","my_grid_dynamic","my_grid_static","radars")])  ## variables to keep
        gc()
        
        #melt annual data
        annual<-NULL
        allperiod<-c('eOct','lOct','eNov','lNov','eDec','lDec','eJan', 'lJan','eFeb','lFeb','eMar',"lMar")
        allperiodland<-c(allperiod,'land')
        adynamic<-dynamicd[,!grepl(paste0(allperiodland,collapse = "|"), colnames(dynamicd))]
        ref<-data.table::melt(setDT(adynamic),measure.vars=patterns(alist),
                              variable.name = "year", value.name=alist,id.vars="id")
        ref$year<-as.numeric(years[match(ref$year, seq(1:length(years)))])
        adynamicland<-dynamicd[,!grepl(paste0(allperiod,collapse = "|"), colnames(dynamicd)) & grepl("land|id", colnames(dynamicd))]
        refland<-data.table::melt(setDT(adynamicland),measure.vars=patterns(alist),
                                  variable.name = "year", value.name=llist,id.vars="id")
        refland$year<-as.numeric(years[match(refland$year, seq(1:length(years)))])
        annual<-merge(ref,refland,by=c("id","year"))
        annual<-annual %>% distinct(id, year, .keep_all = TRUE)
        nostatic<-merge(nostatic,annual,by=c("id","year"), all.x=T)
        nostatic<-nostatic[complete.cases(nostatic),]
        ##output RDS file for each season
        saveRDS(nostatic,paste0(path,project,"_dynamic_",m,"_",tilename,"_",r,".rds"))
        gc()
      }
    }
    }   
  
  # for smaller tiles  
  else {
    #fix nass column names
    #nfiles<-dfiles[grep("^nass",dfiles)]
    #for (n in nfiles){
    #one<-readRDS(n)
    ##names(one)[names(one) == 'id_2021'] <- 'id'
    ##names(one)[names(one) == 'land_2km_dev'] <- 'land_2km_dev_2021'
    #if("id.id" %in% colnames(one)){one<-subset(one, select = -c(id.id))} #delete id.id field
    #yy<-years[as.character(years) %in% strsplit(n, "[_|.]")[[1]]]
    #if(grepl("^land*",names(one)[1])){colnames(one)[1:length(one)-1]<-paste0(colnames(one)[1:length(one)-1],"_",yy)}
    #if(grepl("^id*",names(one)[1]))colnames(one)[2:length(one)]<-paste0(colnames(one)[2:length(one)],"_",yy)
    #saveRDS(one,n)
    #}
  
  dynamicd<-dfiles %>%
  map_dfc(readRDS)
  
  dynamicd<-as.data.frame(dynamicd)
  id_colname <- grep("^id", names(dynamicd), value = TRUE)[1]
  id <- dynamicd[, id_colname, drop = FALSE]
  colnames(id)<-"id"
  dynamicd<-dynamicd[,!grepl("^id", names(dynamicd))]
  dynamicd<-dynamicd[,grepl(c("2019|2020|2021|2022"), colnames(dynamicd))] #need to populate list of years automatically
  dynamicd<-cbind(id,dynamicd)
  dynamicd<-as.data.frame(dynamicd)
  gc()
  
  for (m in months){
    pdynamic<-dynamicd[,grepl(c(paste0("e",m,"|l",m)), colnames(dynamicd))]
    #dynamicd<-cbind(id,dynamicd)
    #names(dynamicd) <- gsub(x = names(dynamicd), pattern = "t2", replacement = "tmn_2")
    #names(dynamicd) <- gsub(x = names(dynamicd), pattern = "_all", replacement = "")
    pdynamic<-as.data.frame(pdynamic)
  
    ## melt bimonthly data
    period<-c(paste0("e",m),paste0("l",m))
    nostatic<-CJ(id$id, as.numeric(years), period)
    names(nostatic)<-c("id","year","period")
    for (b in blist){
      bdynamic<-pdynamic[,grepl(b, colnames(pdynamic))]
      #pdynamic<-pdynamic[,grepl(c(paste0("e",m,"|l",m)), colnames(pdynamic))]
      bdynamic<-cbind(id,bdynamic)
      ref<-data.table::melt(setDT(bdynamic), id.vars="id")
      ref$variable<-as.character(ref$variable)
      ref$year<-as.numeric(sapply(strsplit(ref$variable, "_"), "[", 2))
      ref$period<-sapply(strsplit(ref$variable, "_"), "[", 3)
      if (b=="ndvi"){ref$period<-gsub(".tif","",ref$period)}
      names(ref)[3]<-b
      ref<-ref[,c(1,3:5)]
      gc()
      ref<-ref %>% distinct(id, year, period, .keep_all = TRUE)
      nostatic<-merge(nostatic,ref,by=c("id","year","period"),all.x=T)
      gc()
    }
    
    nostatic<-nostatic[complete.cases(nostatic),]
    nostatic$period<-as.factor(nostatic$period)
    #rm(list=ls()[! ls() %in% c("nostatic","season","my_grid_dynamic","my_grid_static","radars")])  ## variables to keep
    gc()
    
    #melt annual data
    annual<-NULL
    allperiod<-c('eOct','lOct','eNov','lNov','eDec','lDec','eJan', 'lJan','eFeb','lFeb','eMar',"lMar")
    allperiodland<-c(allperiod,'land')
    adynamic<-dynamicd[,!grepl(paste0(allperiodland,collapse = "|"), colnames(dynamicd))]
    ref<-data.table::melt(setDT(adynamic),measure.vars=patterns(alist),
                          variable.name = "year", value.name=alist,id.vars="id")
    ref$year<-as.numeric(years[match(ref$year, seq(1:length(years)))])
    adynamicland<-dynamicd[,!grepl(paste0(allperiod,collapse = "|"), colnames(dynamicd)) & grepl("land|id", colnames(dynamicd))]
    refland<-data.table::melt(setDT(adynamicland),measure.vars=patterns(alist),
                              variable.name = "year", value.name=llist,id.vars="id")
    refland$year<-as.numeric(years[match(refland$year, seq(1:length(years)))])
    annual<-merge(ref,refland,by=c("id","year"))
    annual<-annual %>% distinct(id, year, .keep_all = TRUE)
    nostatic<-merge(nostatic,annual,by=c("id","year"), all.x=T)
    nostatic<-nostatic[complete.cases(nostatic),]
    ##output RDS file for each season
    saveRDS(nostatic,paste0(path,project,"_dynamic_",m,"_",tilename,".rds"))
    gc()
  }
}
  }
}

##################################################################
# STEP 6. Output tifs of covariates to verify they look ok       #
##################################################################
{
  library(rasterDT)
  y=2021
  p="eMar"
  covar<-nostatic[nostatic$year==y & nostatic$period==p,]
  nums <- sapply(covar, is.numeric)
  covar<-subset(covar,select=c(nums))
  covar<-unique(covar)
  dir.create(paste0(path,"/tifs/"),mode="0777",showWarnings = F,recursive=T)
  rastergrid<-raster(paste0("/home/shared_dir/",project,"/data/",tolower(project),"_rastergrid.tif")) ## raster grid
  # loop through variables
  for (v in 3:length(names(covar))){
    covars<-subset(covar,select=c(1,v))
    sub_raster<-subsDT(rastergrid,covars,by=1,which=2,filename=paste0(path,"/tifs/",names(covar)[v],"_",as.character(y),"_",p,".tif"),format="GTiff",overwrite=T, bylayer=T)
    plot(sub_raster, main=paste0(names(covar)[v],y,p))
  }
  # output static variables as tifs
  covar<-my_grid_static
  covar<-subset(covar,select=c("id","lat_n","lon_e","dlake","driver","dradar","groundht","rel_elev"))
  covar<-st_drop_geometry(covar)
  for (v in 2:length(names(covar))){
    covars<-subset(covar,select=c(1,v))
    sub_raster<-subsDT(rastergrid,covars,by=1,which=2,filename=paste0(path,"/tifs/",names(covar)[v],".tif"),format="GTiff",overwrite=T, bylayer=T)
    plot(sub_raster, main=paste0(names(covar)[v]))
  }
  
}
