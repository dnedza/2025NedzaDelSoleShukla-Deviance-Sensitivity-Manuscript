##This script inputs consolidated GCM time series representing the IPCC Regional Atlas regions (see IPCCRegionalAtlas.timeseries.consolidate.R) and conducts deviance analysis using the deviance.AnyAR.FixNoise.R script provided by Dr. Timothy DelSole
##Written by Douglas Nedza, November 13, 2024
##
##Note that if deviance is calculated using disparate sample sizes, that deviance values can not be directly compared, as deviance values scale directly with sample size. This is particularly relevant when ensemble sizes contain different numbers of ensemble members. 

rm( list = ls());

print( date() );

##### CMIP6 MONTHLY SAT
domain = 'global';
#varbl = 'tas';
#varbl.nc = 'tas';
varbl = 'ts';
varbl.nc = 'ts';
realm =  'atmos';
scenario = 'historical';
#scenario = 'piControl';
timefreq = 'mon';
dataset = 'CMIP6';
project = 'CMIP';

##### ERA5 Reanalysis
era5.varbl = '2t';
era5.varbl.nc = 'VAR_2T';
##Note that all variables for each year are stored in one folder
##Note that the file names contain a unique numerical identifier for each variable, in addition to the variable name
era5.scenario = 'ERA5';
#load('/glade/work/dnedza/IPCCRegionalAtlasProjection/ipcc.global.2t_Amon_ERA5.consolidate.cmip6.RData')

timefreq2 = timefreq
if (timefreq == 'mon') {
	if (realm == 'atmos') {
		timefreq2 = 'Amon'
	} else if (realm == 'ocean') {
		timefreq2 = 'Omon'
	} else stop('do not recognize realm')
}

domain.say = domain
if (domain != 'AMOC.max') domain.say = paste('ipcc',domain,sep='.')

alpha      = 0.05

forcing.type = 'poly';
npoly      = 2


### CYCLOSTATIONARY
#order.pic  = 12
#mperiod    = 12
#nharm      = 6

### STATIONARY
order.pic  = 1
#order.pic = 3;
nharm      = 6 
#nharm = 3;
mperiod    = 1

##Region Selection
reg.select = 'all';
#reg.select = 'Land';
#reg.select = 'Ocean';

library(lubridate)

#start.hist.date = as.Date('1979-01-16',format='%Y-%m-%d')
start.hist.date = as.Date('1950-01-16',format='%Y-%m-%d');##Updated with extended ERA5 data.
end.hist.date = as.Date('2014-12-16',format='%Y-%m-%d')
print( paste( start.hist.date, end.hist.date ) );

#test.order = c( 'noise','ar','cycle','forcing','intercept');
#test.order = c('noise','ar','cycle','forcing' ); ##Exclude the intercept term
test.order = c( 'noise','ar','cycle' );
print( test.order );

file.suffix = paste( 'p',order.pic,'m',mperiod,'h',nharm,'n',npoly,sep='');

suffix     = paste('P= ',order.pic,'; mperiod= ',mperiod,'; nharm= ',nharm,'; npoly= ',npoly,sep='')
print( suffix );

dir.data = '';
era5.in = paste( 'Upload_',domain.say,'.',era5.varbl,'_',timefreq2,'_',dataset,'_',era5.scenario,'.consolidate.RData',sep='' );
load( paste( dir.data, era5.in,sep='') );
dir.out = '';
era5.list = master.list;
file.in = paste( 'Upload_',domain.say,'.',varbl,'_',timefreq2,'_', dataset,'_',scenario,'.consolidate.RData',sep='' );
print( file.in );
load( paste( dir.data, file.in, sep = '' ) );


ipcc.region.incl = 1:58;##There are 58 regions, plus sometimes an additional region associated with 'missing points' which are not associated with any specific region due to small gaps in between regions based on the provided region boundaries. 

    
ipcc.incl.ind = NULL;
for( i in ipcc.region.incl){
    ##Determine the appropriateness of the region.
    if( master.list$metadata.list$ipcc.metadata$Type[i] == reg.select ) ipcc.incl.ind = c( ipcc.incl.ind, i );
    #IPCC_WGI_reference_regions_v4@data$Type
}
if( length( ipcc.incl.ind ) > 0 ) ipcc.region.incl = ipcc.region.incl[ipcc.incl.ind];
ipcc.region.num = length( ipcc.region.incl );
print( paste( 'Proceeding with', ipcc.region.num, 'IPCC Regions' ) );

##Add ERA5 to the model.list
model.num = length( master.list$model.list );
master.list$model.list[[model.num+1]] = era5.list$model.list[[1]];
names( master.list$model.list )[model.num+1] = names( era5.list$model.list )[1];
obs.ind = length( master.list$model.list );

dir.Rlib = "";
source(paste(dir.Rlib,'gev.R',sep=''))
source(paste(dir.Rlib,'mic.master.R',sep=''))
source(paste(dir.Rlib,'LjungBox.R',sep=''))
source(paste(dir.Rlib,'diff.regression.nested.mult.R',sep=''))
source(paste(dir.Rlib,'timeseries2Varx.cyclo.R',sep=''))
#source(paste(dir.Rlib,'pdf.eps.R',sep=''))
source(paste(dir.Rlib,'deviance.AnyAR.FixNoise.R',sep=''))

incl.model.ind = 1:length( master.list$model.list )
##Select a Consistent Date Range for all data sources
incl.date.list = list();
for( mod in incl.model.ind ){
    ##ERA5 saves dates as the first day of the month, where as CMIP saves dates as the 16 of the month.  Generalize the logic to find the start and end dates.
    start.date.ind = which( month( master.list$model.list[[mod]]$pc.time ) == month( start.hist.date) & year( master.list$model.list[[mod]]$pc.time ) == year( start.hist.date ) );
    #start.date.ind = which( as.Date( master.list$model.list[[mod]]$pc.time ) == start.hist.date );
    end.date.ind = which( month( master.list$model.list[[mod]]$pc.time ) == month( end.hist.date) & year( master.list$model.list[[mod]]$pc.time ) == year( end.hist.date ) );
    #end.date.ind = which( as.Date( master.list$model.list[[mod]]$pc.time ) == end.hist.date );
    if( any( is.na( c( start.date.ind, end.date.ind ) ) ) ) stop( 'Error in finding start and end date indicies.' );
    incl.date.list[[mod]] = list( incl.date.ind = start.date.ind:end.date.ind );
}    

ntime = length( incl.date.list[[incl.model.ind[1]]]$incl.date.ind );

for( mod in incl.model.ind ){
    if( ntime != length( incl.date.list[[mod]]$incl.date.ind ) ){
        stop( paste( 'Length of time for model', incl.model.ind[mod], 'is inconsistent' ) );
    } 
}

##Create the forcing time series.

f.ts = matrix( poly( 1:ntime, npoly ), ncol = npoly );
forcing.names    = paste('poly',1:npoly,sep='')


print( date());

##Calculate the deviance using each ensemble member as a sample.
dev.list = list();
f.ts = matrix( poly( 1:ntime, npoly ), ncol = npoly );
forcing.names    = paste('poly',1:npoly,sep='')
for( mod in incl.model.ind ){
    message( '%%%%%%%%%%%%%%%%%%%%%%' );
    message( paste( 'Begin Mod = ', names( master.list$model.list )[mod], mod, '/', length( incl.model.ind ), sep = ' ' ) );
    ens.list = list();
    ens.num = length( master.list$model.list[[mod]]$ens.unique )

    for( en in 1:ens.num ){
        
        mod2.list = list();

        message( paste( 'Begin Ens Mem: ', en, date() ) );
        if( ens.num > 1 ){
            ##If there are multiple ensemble members.  This changes the indexing of the data.
            data1 = master.list$model.list[[mod]]$pc.val[incl.date.list[[mod]]$incl.date.ind,ipcc.region.incl,en,drop=FALSE];
        } else{
            ##If there is only one ensemble member.
            data1 = master.list$model.list[[mod]]$pc.val[incl.date.list[[mod]]$incl.date.ind,ipcc.region.incl,drop=FALSE];  
            dim( data1 ) = c( ntime, ipcc.region.num, 1 );
        }
        dates1 = as.Date( master.list$model.list[[mod]]$pc.time[incl.date.list[[mod]]$incl.date.ind] );
        ##Rearrange the indices to align with the deviance function order.
        data1 = aperm( data1, c( 1,3,2 ) );

        ##Restrict deviance calculations to the observations (for all ensemble members). The computation cost of computing deviance for all combinations is too large to conduct without a hypothesis regarding their value.
        mod2.set = obs.ind;
        for( mod2 in mod2.set ){
        #for( mod2 in mod:model.num ){
            
            #print( paste( 'Begin Mod2 = ', names( master.list$model.list )[mod2] ) );
            dates2 = as.Date( master.list$model.list[[mod2]]$pc.time[incl.date.list[[mod2]]$incl.date.ind] );

            ens2.list = list();
            ens2.num = length( master.list$model.list[[mod2]]$ens.unique );

            if( mod == mod2 ){
                for( en2 in en:ens2.num ){
                    if( ens2.num > 1 ){
                        data2 = master.list$model.list[[mod2]]$pc.val[incl.date.list[[mod2]]$incl.date.ind,ipcc.region.incl,en2,drop=FALSE];
                    } else {
                        data2 = master.list$model.list[[mod2]]$pc.val[incl.date.list[[mod2]]$incl.date.ind,ipcc.region.incl,drop=FALSE];
                        dim( data2 ) = c( ntime, ipcc.region.num, 1 );
                    }
                    data2 = aperm( data2, c( 1,3,2 ) );

                    
                    dev.out = deviance.AnyAR.FixNoise( data1, data2, dates1, dates2, f.ts, f.ts, ntime, ntime, 1, 1, nspace = ipcc.region.num, npoly, forcing.names, order.pic, nharm, mperiod, test.order.call=test.order );
                    #dev.table.output[mod1, mod2, , ] = dev.out$dev.table;

                    ens2.list[[en2]] = list( dev.out = dev.out$dev.table );

                }
            } else{
                for( en2 in 1:ens2.num ){
                    if( ens2.num > 1 ){
                        data2 = master.list$model.list[[mod2]]$pc.val[incl.date.list[[mod2]]$incl.date.ind,ipcc.region.incl,en2,drop=FALSE];
                    } else {
                        data2 = master.list$model.list[[mod2]]$pc.val[incl.date.list[[mod2]]$incl.date.ind,ipcc.region.incl,drop=FALSE];
                        dim( data2 ) = c( ntime, ipcc.region.num, 1 );
                    }
                    data2 = aperm( data2, c( 1,3,2 ) );

                    dev.out = deviance.AnyAR.FixNoise( data1, data2, dates1, dates2, f.ts, f.ts, ntime, ntime, 1, 1, nspace = ipcc.region.num, npoly, forcing.names, order.pic, nharm, mperiod, test.order.call=test.order, monte.carlo = FALSE );
                    #dev.table.output[mod1, mod2, , ] = dev.out$dev.table;
                    #print( dev.out$dev.table )
                    ens2.list[[en2]] = list( dev.table = dev.out$dev.table );
                }

            }

            mod2.list[[mod2]] = list( ens2.list = ens2.list, ens2.num = ens2.num );
        }

        ens.list[[en]] = list( mod2.list = mod2.list );
        
    }
    dev.list[[mod]] = list( ens.list = ens.list, ens.num = ens.num );
}
names( dev.list ) = names( master.list$model.list );

metadata.list  = list( model.name = master.list$metadata.list$model.name, neof = master.list$metadata.list$neof, ipcc.region.incl = ipcc.region.incl, forcing.type = forcing.type, npoly = npoly, ipcc.metadata = master.list$metadata.list$ipcc.metadata, suffix = suffix, file.suffix = file.suffix );

master.list = list( dev.list = dev.list, metadata.list = metadata.list );
fout = paste(dir.out,'Upload_',domain.say,'.',varbl,'_',timefreq2,'_',dataset,'_',scenario,'.deviance.',file.suffix, '.', reg.select, '.RData',sep='');
print( fout )
print( paste( object.size( master.list ) / 1024 / 1024, 'Megabytes' ) );

save(master.list,file=fout)
print( date());



