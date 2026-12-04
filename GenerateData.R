#==== libraries ====
library(dataRetrieval)
library(tidyverse)
library(lubridate)
library(VIM)

#=== Anatone day lengths fit to 3 par =====
dl <- read.csv("data/anatone.daylengths.csv")
daylength <- cbind.data.frame(day=1:365,time=NA)
doy <- 0
for(i in 2:13){for(j in 1:31){
  if(!is.na(dl[j,i])){
    doy <- doy + 1; 
    daylength$day[doy] <- doy;
    hold <- as.numeric(str_split(dl[j,i],":")[[1]]); 
    daylength$time[doy]<- hold[1] + hold[2]/60
  }
}}

#==== Water Flow & Temp. data ====
# Flow data are not used in the current model

dvtemp <- read_waterdata_daily(
  monitoring_location_id = "USGS-13334300",
  parameter_code = c("00010"),
  time = c("1960-10-01", "2022-09-30"),
  skipGeometry = TRUE )

dvflow <- read_waterdata_daily(
  monitoring_location_id = "USGS-13334300",
  parameter_code = c("00060"),
  time = c("1960-10-01", "2022-09-30"),
  skipGeometry = TRUE )

dvtemp1 <- dvtemp %>% 
  select(parameter_code,statistic_id,time,value) %>%
  pivot_wider(names_from=statistic_id,values_from=value) %>%
  rename(max=`00001`) %>% 
  rename(min=`00002`) %>% 
  rename(mean=`00003`) %>% 
  mutate(ana.temp = (max + min)/ 2) %>%
  rename(Date=time) %>%
  select(-c(parameter_code,max,min,mean))

dvflow1 <- dvflow %>% 
  rename(ana.flow=`value`) %>% 
  rename(Date=time) %>%
  select(Date,ana.flow) 

alldates <-cbind.data.frame("Date" = seq(as.Date("1960-10-1"),as.Date("2022-09-30")))
data0 <- left_join(alldates,dvflow1,by=join_by(Date))
data0 <- full_join(data0,dvtemp1,by=join_by(Date)) %>% arrange(Date) %>%
  dplyr::select(Date,ana.flow,ana.temp) %>% 
  mutate(year=year(ymd(Date)))%>%
  mutate(day=yday(ymd(Date)))

data01 <- cbind.data.frame(data0,zDOY.WY(data0[,c("year","day")])[,3:4]) %>%
  dplyr::select(Date,WY,WYdoy,ana.flow,ana.temp) %>% rename(year=WY) %>% rename(doy=WYdoy)
data01 <- data01[data01$year <= 2022,]
    tempimpute <- kNN(data01[,c("doy","ana.temp")])[,c("ana.temp","ana.temp_imp")]

data02 <- cbind.data.frame(data01,ana.temp.fill = tempimpute$ana.temp,ana.temp.impute=tempimpute$ana.temp_imp)
    flowimpute <- kNN(data01[,c("doy","ana.flow")])[,c("ana.flow","ana.flow_imp")]
data02 <- cbind.data.frame(data02,ana.flow.fill = flowimpute$ana.flow,ana.flow.impute=flowimpute$ana.flow_imp)
data02 <- data02[data02$doy <= 365,]    
for(year in data02$year){
  I <- data02$year == year
  data02$gMeanWater[I] <- mean(data02$ana.temp.fill[I],na.rm=TRUE)
  data02$gMedianWater[I] <- median(data02$ana.temp.fill[I],na.rm=TRUE)
}

#==== Snow Water Equivalent ====
# Load file
sweApr1 <- read.csv("./data/sweApril1.csv")
# Use the mean (default)
data02 <- left_join(data02,sweApr1 %>% dplyr::select(c(year,mean)),by="year") %>% rename(swe=mean) 
# Consider using median and push this through  # Results in increased optim value ~ 5%
# data02 <- left_join(data02,sweApr1 %>% dplyr::select(c(year,median)),by="year") %>% rename(swe=median) 


#==== Air data ====

# Lewiston Air 
# Request was made at web site behind https://www.ncdc.noaa.gov/cdo-web/
# site is Lewiston,ID
# data set is 'Daily Summaries'
# data through a complete water year (ends 9-30)

# ONLY AIR and PRECIP 
library(tidyverse)
library(VIM)


# Original AIR data source is Lewiston
air0 <- read.csv("./data/Lewiston.Air.csv")
air0 <- as_tibble(air0) %>% mutate(Date=as.Date(DATE,format="%m/%d/%Y")) %>%
  mutate(TavgComp = (TMAX + TMIN)/2 ) %>% mutate(Precip=PRCP) %>%
  dplyr::select(-c(STATION,NAME,DATE,TAVG,TMAX,TMIN,SNOW,SNWD))
newair0 <- kNN(air0,variable="TavgComp")
air0 <- newair0 %>% select(-TavgComp_imp)

# # Alternative from Salmon ID
# air0 <- read.csv("./data/salmonIDUSC00108080/SalmonKSRA.Air.csv")
# air0 <- air0 %>% mutate(Date=ymd(DATE)) %>%
#                  mutate(TavgComp = TavgCompfill) %>%
#                  mutate(Precip=PRCP) %>% select(-c(STATION,NAME,SNOW,SNWD,TMAX,TMIN,TavgCompfill,TavgCompfill_imp))


# # Alternative from Boise, ID
# air0 <- read.csv("./data/boiseairterminalUSW00024131/Boise.Air.csv")
# air0 <- air0 %>% mutate(Date=ymd(DATE)) %>%
#                 mutate(TavgComp = TAVG) %>%
#                 mutate(Precip=PRCP) %>% select(-c(STATION,NAME,SNOW,SNWD,TMAX,TMIN))

air0 <- air0[!is.na(air0$TavgComp),]
air0 <- air0 %>% mutate(year = year(Date)) %>% mutate(jul=yday(Date))%>% mutate(Tair = (TavgComp-32)*5/9  ) 
# Move everything to  Water Year time. Clip for 365 day year and end WY 2022

air1 <- cbind.data.frame(air0,zDOY.WY(cbind.data.frame(air0$year,air0$jul))[,3:4])
air1 <- air1[air1$WY >= 1961 & air1$WY <= 2022,]
air1 <- air1[air1$WYdoy <= 365,]
air1$Precip[is.na(air1$Precip)] <- 0 

air2 <- air1  %>% rename(doy=WYdoy) %>% 
  dplyr::select(-year) %>% 
  rename(year=WY) %>% 
  dplyr::select(-PRCP) %>%
  dplyr::select(-Precip)

# df <- left_join(water0,air2 %>% dplyr::select(-Date),by=c("year","doy")) 

#==== Air regime metrics  ====

metrics <- NULL
for(y in unique(air2$year)){ 
  I <- air2$year == y
  air <- air2$Tair[I]
  springairA <-  mean(air[183:212],na.rm=TRUE)
  springairMar <-  mean(air[152:182],na.rm=TRUE)
  springairMay <-  mean(air[213:244],na.rm=TRUE)
  summerairJA <- mean(air[274:335],na.rm=TRUE)
  winterairDJ <- mean(air[62:123],na.rm=TRUE)
  gMeanAir <- mean(air,na.rm=TRUE)
  gMedianAir <- median(air,na.rm=TRUE)
  if(y >= 1988) swemean <- sweApr1[sweApr1$year==y,"mean"] else swemean <- "NA"
  if(y >= 1988) swemedian <- sweApr1[sweApr1$year==y,"median"] else swemedian <- "NA"
  metrics <- rbind.data.frame(metrics,
                              cbind.data.frame(year=y,gMeanAir,gMedianAir,springairA,summerairJA,winterairDJ,swemean,swemedian), make.row.names= F)
}

# Add the metrics to air 2 so it can be fit properlay
air3<- cbind.data.frame(air2,"gMeanAir"=NA, 
                        "gMedianAir"=NA,
                        "summerairJA"=NA,
                        "winterairDJ"=NA,
                        "AirregimeGlobal"=NA,
                        "AirregimeCovars"=NA)
for(year in air3$year){
  I <- air3$year == year
  air3$gMeanAir[I]    <- metrics$gMeanAir[metrics$year==year]
  air3$gMedianAir[I]  <- metrics$gMedianAir[metrics$year==year]
  air3$summerairJA[I] <- metrics$summerairJA[metrics$year==year]
  air3$winterairDJ[I] <- metrics$winterairDJ[metrics$year==year]
}

save(sweApr1,air3,metrics,data02,file="Generated.Data.Rdata")

