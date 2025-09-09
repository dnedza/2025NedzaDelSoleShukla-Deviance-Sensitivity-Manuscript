##This script inputs the deviance calculated in IPCCRegionalAtlasDevianceAnalysis.r and creates appropriate plots of the output.
##Douglas Nedza, January 29, 2025

rm( list = ls());

print( date() );

##### CMIP6 MONTHLY SAT
domain = 'global';
varbl = 'ts';
varbl.nc = 'ts';
#varbl = 'tas';
#varbl.nc = 'tas';
realm =  'atmos';
scenario = 'historical';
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

forcing.type = 'ens.mean';
forcing.type = 'global.mean';
forcing.type = 'poly';
npoly      = 2; #1, 5 for p1h6



### CYCLOSTATIONARY
#order.pic  = 12
#mperiod    = 12s
#nharm      = 6

### STATIONARY
order.pic = 1
order.pic  = 3  
#nharm = 3;
nharm     = 6
mperiod    = 1

##Region Selection
reg.select = 'all';
#reg.select = 'noPoles';
#reg.select = 'Land';
#reg.select = 'Ocean';

library(lubridate)

#start.hist.date = as.Date('1979-01-16',format='%Y-%m-%d')
start.hist.date = as.Date('1950-01-16',format='%Y-%m-%d')

end.hist.date = as.Date('2014-12-16',format='%Y-%m-%d')

#test.order = c( 'noise','ar','cycle','forcing','intercept');
#test.order = c('noise','ar','cycle','forcing' ); ##Exclude the intercept term
test.order = c( 'noise', 'ar', 'cycle');
test.order = c( test.order, 'Total' );
tnum = length( test.order );


suffix = paste('P= ',order.pic,'; mperiod= ',mperiod,'; nharm= ',nharm,'; npoly= ',npoly,sep='')

file.suffix = paste( 'p',order.pic,'m',mperiod,'h',nharm,'n',npoly,sep='');

#dir.data = "/glade/work/dnedza/IPCCRegionalAtlasDeviance/";
dir.data = "";
dir.img = "";
#dir.img = '/glade/u/home/dnedza/IPCCRegionalAtlas/IPCCRegionalAtlasImages/';
file.in = paste( 'Upload_',domain.say,'.',varbl,'_',timefreq2,'_',dataset,'_',scenario,'.deviance.',file.suffix, '.', reg.select, '.RData',sep='');
img.name = paste( 'Upload_',domain.say,'.',varbl,'_',timefreq2,'_',dataset,'_',scenario,'.deviance.',file.suffix, '.', reg.select, '.images.pdf',sep='');
print( file.in );
print( paste( dir.img, img.name, sep = '' ) );

load( paste( dir.data, file.in, sep = '' ) );

model.num = length( master.list$dev.list );

obs.ind = which( names( master.list$dev.list ) == era5.scenario );
model.ind = 1:length( master.list$dev.list )[-obs.ind];

pdf( paste( dir.img, img.name, sep = '' ) );

##Pull a Matrix of Deviance Values relative to observations.
obs.ind = which( names( master.list$dev.list ) == era5.scenario );

modname = names( master.list$dev.list )[-obs.ind];##Later modified to represent models that do not have corresponding climate sensitivity values, or are excluded from the total deviance plots due to 'extreme' deviance values. 


##Extract the deviance values for all ensemble members against observations (only 1 ensemble member in observations).

dev.ens.mat = NULL;
dev.ens.min.mat = NULL;
dev.ens.max.mat = NULL;
dev.ens.mean.mat = NULL;
ens.size.vec = NULL;
crit.ens.mat = NULL;

for( mod in (1:model.num)[-obs.ind] ){
    ens.size.vec = c( ens.size.vec, master.list$dev.list[[mod]]$ens.num );

    min.temp = 0;
    max.temp = 0;
    mean.accum = 0;
    for( en in 1:master.list$dev.list[[mod]]$ens.num ){
       mean.accum = mean.accum + master.list$dev.list[[mod]]$ens.list[[en]]$mod2.list[[obs.ind]]$ens2.list[[1]]$dev.table[,'deviance'];
        if( en == 1 ){
            min.temp = mean.accum;
            max.temp = mean.accum;
        }else {
            min.temp = pmin( min.temp, master.list$dev.list[[mod]]$ens.list[[en]]$mod2.list[[obs.ind]]$ens2.list[[1]]$dev.table[,'deviance'] );
            max.temp = pmax( max.temp, master.list$dev.list[[mod]]$ens.list[[en]]$mod2.list[[obs.ind]]$ens2.list[[1]]$dev.table[,'deviance'] );
        }
            
        dev.ens.mat = rbind( dev.ens.mat, master.list$dev.list[[mod]]$ens.list[[en]]$mod2.list[[obs.ind]]$ens2.list[[1]]$dev.table[,'deviance'] );
        crit.ens.mat = rbind( crit.ens.mat, master.list$dev.list[[mod]]$ens.list[[en]]$mod2.list[[obs.ind]]$ens2.list[[1]]$dev.table[,'crit(chisq)'] );
                            
    }
    dev.ens.min.mat = rbind( dev.ens.min.mat, min.temp );
    dev.ens.max.mat = rbind( dev.ens.max.mat, max.temp );
    dev.ens.mean.mat = rbind( dev.ens.mean.mat, mean.accum / en );
}    

dev.ens.corr = cor( dev.ens.mat );
dev.ens.mean.corr = cor( dev.ens.mean.mat );


##Create plots relative to the ECS data.
if( dataset == 'CMIP6' ){
    ecs.data = read.table( file = 'Upload_CMIP6ECS.txt', sep = ' ', header = TRUE );
} else if( dataset == 'CMIP5' ){
    ecs.data = read.table( file = 'CMIP5ECS.txt', sep = ' ', header = TRUE )
}

ecs.column = which( colnames( ecs.data ) == 'ECS.C.' );
cloud.column = which( colnames( ecs.data ) == 'Cloud' );
tcr.column = which( colnames( ecs.data ) == 'TCR.C.' );

##Identify the correct ECS and TCR values for the models in the analysis.  
##Repeat these values based on the ensemble size.

ecs.value = NULL;
ecs.ens.value = NULL;
cloud.value = NULL;
cloud.ens.value = NULL;
tcr.value = NULL;
tcr.ens.value = NULL;
for( mod in (1:model.num)[-obs.ind] ){
    ecs.ind = NA;
    ecs.ind = which( names( master.list$dev.list )[mod] == ecs.data[,'Model'] );
    #if( mod == 8 ) stop( ecs.ind )
    if( !isTRUE( ecs.ind > 0 ) ){
    #if( names( master.list$great.list )[mod] == 'CanESM5-1' ){
        print( paste( 'No matching ECS Data found for', names( master.list$dev.list )[mod] ) );
        #modname[mod] = paste( modname[mod], '*', sep = '' );
        ecs.value = c( ecs.value, NA );
        ecs.ens.value = c( ecs.ens.value, rep( NA, master.list$dev.list[[mod]]$ens.num ) );
        cloud.value = c( cloud.value, NA );
        cloud.ens.value = c( cloud.ens.value, rep( NA, master.list$dev.list[[mod]]$ens.num ) );
        tcr.value = c( tcr.value, NA );
        tcr.ens.value = c( tcr.ens.value, rep( NA, master.list$dev.list[[mod]]$ens.num ) );
    } else {
        ecs.value = c( ecs.value, ecs.data[ecs.ind,ecs.column] )
        ecs.ens.value = c( ecs.ens.value, rep( ecs.data[ecs.ind,ecs.column], master.list$dev.list[[mod]]$ens.num ) );
        cloud.value = c( cloud.value, ecs.data[ecs.ind,cloud.column] )
        cloud.ens.value = c( cloud.ens.value, rep( ecs.data[ecs.ind,cloud.column], master.list$dev.list[[mod]]$ens.num ) );
        tcr.value = c( tcr.value, ecs.data[ecs.ind,tcr.column] );
        tcr.ens.value = c( tcr.ens.value, rep( ecs.data[ecs.ind,tcr.column], master.list$dev.list[[mod]]$ens.num ) );
    }
}

for( mod in 1:(model.num-1) ){
    if( is.na( ecs.value[mod] ) ){
        modname[mod] = paste( modname[mod], '*', sep = '' );
    }
}


##Create a set of barplots using the ensemble mean values, which are consistent across models (based on sample size, and make the visual differences between models more interpretable. 
ascend = order( dev.ens.mean.mat[,tnum] );



for( te in tnum ){

##Do not plot the per model deviance values, as the sample sizes vary, the deviance measure varies with sample size (but not the critical value)
#line.fit = lm( ecs.value ~ dev.mat[-obs.ind,te], na.action = na.exclude );
##Refit the line without models that have ECS values greater than 4K
    
##There is an issue with adding the linear models using abline() if the plot is made with logarithmic axes (January 23, 2025)
#plot( x = dev.mat[-obs.ind,te], y = ecs.value, xlim = c( min( crit.ens.mat[1,te], dev.mat[-obs.ind,te] ), max( dev.mat[-obs.ind,te] ) ), cex = 2, lwd = 2, main = paste( test.order[te], 'Deviance vs ECS ERA5 1979-2014\n', great.domain, great.realm, varbl, dataset, scenario ) )
#for( mod in (1:model.num)[-obs.ind] ){
#    if( master.list$great.list[[mod]]$ens.num == 1 ){
#        points( x = dev.mat[mod,te], y = ecs.value[mod], pch = 1, col = 2, cex = 2, lwd = 4 ) 
#    }
#}
#abline( line.fit, col = 3, lwd = 4, lty = 1 );
#abline( v = crit.ens.mat[1,te], lwd = 2, lty = 1 ); ##Note that the critical value should be independent of model/ensemble size.
#legend( 'topright', legend = c( paste( 'Line Fit', round(summary(line.fit)$coefficients['dev.mat[-obs.ind, te]','Estimate'], 3 ), round( summary( line.fit )$coefficients['dev.mat[-obs.ind, te]','Pr(>|t|)'], 3 ) ), paste( 'Sel Line Fit', round(summary(sel.line.fit)$coefficients['dev.mat[-c(obs.ind, sel.ind), te]','Estimate'], 3 ), round( summary( sel.line.fit )$coefficients['dev.mat[-c(obs.ind, sel.ind), te]','Pr(>|t|)'], 3 ) ) ), col = c( 3, 5), lwd = 4 );


ens.line.fit = lm( ecs.ens.value ~ dev.ens.mat[,te], na.action = na.exclude );

mean.line.fit = lm( y ~ x, data = data.frame( y = ecs.value, x = dev.ens.mean.mat[,te] ), na.action = na.exclude );
newdata = data.frame( x = seq( 0, max( 1.1 * dev.ens.mean.mat[,te] ), 10 ) )
mean.line.pred = predict( mean.line.fit, newdata = newdata, interval = 'prediction', level = 0.95 );
mean.line.conf = predict( mean.line.fit, newdata = newdata, interval = 'confidence', level = 0.95 );
                   
dev.out.crit = c( mean(dev.ens.mean.mat[,te]) - 3*sd(dev.ens.mean.mat[,te]), mean(dev.ens.mean.mat[,te]) + 3*sd(dev.ens.mean.mat[,te]) );

dev.outlier = NULL;
dev.outlier = which( dev.ens.mean.mat[,te] < dev.out.crit[1] | dev.ens.mean.mat[,te] > dev.out.crit[2] );
outlier.num = length( dev.outlier );

if( te == tnum ){
    modname[dev.outlier] = paste( modname[dev.outlier], '*', sep = '' );
}
if( outlier.num  > 0 ){
    mean.out.line.fit = lm( y ~ x, data = data.frame( y = ecs.value[-dev.outlier], x = dev.ens.mean.mat[-dev.outlier,te] ), na.action = na.exclude );
    
    newdata.out = data.frame( x = seq( 0.95 * min( dev.ens.mean.mat[-dev.outlier,te] ), 1.05 * max( dev.ens.mean.mat[-dev.outlier,te] ), 10 ) )
    #newdata.out = data.frame( x = seq( 0, 1.05 * max( dev.ens.mean.mat[-dev.outlier,te] ), 10 ) )
    
    mean.out.line.pred = predict( mean.out.line.fit, newdata = newdata.out, interval = 'prediction', level = 0.95 );
    mean.out.line.conf = predict( mean.out.line.fit, newdata = newdata.out, interval = 'confidence', level = 0.95 );
}

if( outlier.num > 0 ){
    matplot( x = newdata.out, y = mean.out.line.pred, lwd = 4, lty = 3, col = 'blue', type = 'l', main = paste( 'ECS vs.', test.order[te], 'Deviance for 2m-Temperature\nERA5 and', dataset, scenario, '1950-2014' ), 
                                                                                                        #file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions', 
                                                                                       xlab = paste( test.order[te], 'Deviance' ), ylab = 'ECS' );
} else {
    matplot( x = newdata, y = mean.line.pred, lwd = 4, lty = 3, col = 3, type = 'l', main = paste( 'ECS vs.', test.order[te], 'Deviance for 2m-Temperature\nERA5 and', dataset, scenario, '1950-2014' ),
                                                                                                  #file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions', 
                                                                                        xlab = paste( test.order[te], 'Deviance' ), ylab = 'ECS' );
}
points( x = dev.ens.mat[,te], y = ecs.ens.value, cex = 2, lwd = 2 );
    
for( mod in (1:model.num)[-c(dev.outlier,obs.ind)] ){
    points( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod], pch = 1, col = 'orange', cex = 2, lwd = 4 );
    if( master.list$dev.list[[mod]]$ens.num == 1 ){
        #points( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod], pch = 1, col = 6, cex = 2, lwd = 4 )
    }
}
if( outlier.num > 0 ){
    for( mod in dev.outlier ){
        #points( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod], pch = 1, col = 2, cex = 2, lwd = 4 );
        #text( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod] - 0.05, labels = names( master.list$dev.list )[mod], cex = 0.5 );
    }
}


abline( v = crit.ens.mat[1,te], col = 1, lwd = 4 );
if( outlier.num > 0 ){
    abline( mean.out.line.fit, col = 'blue', lwd = 4, lty = 1 );
    matlines( x = newdata.out, y = mean.out.line.conf, col = 'blue', lwd = 4, lty = 2 );
    #matlines( x = newdata.out, y = mean.out.line.pred, col = 2, lwd = 4, lty = 3 );
    #legend( 'topright', legend = c( paste( 'All Line p =', round( summary( ens.line.fit )$coefficients['dev.ens.mat[, te]','Pr(>|t|)'], 3 ) ), paste( 'Mean Line', round( summary( mean.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ), paste( 'Mean Out', round( summary( mean.out.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 'white','white',2), lwd = 4 );
    legend( 'topright', legend = c( 'Simulation Deviance', 'Ensemble Mean Deviance', paste( 'Linear Fit, p-value=', round( summary( mean.out.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 'black', 'orange', 'blue' ), lwd = 4, lty = c(NA, NA, 1), pch = c(1, 1, NA), pt.cex = 2 );
} else {
    abline( ens.line.fit, col = 4, lwd = 4, lty = 1 );
    matlines( x = newdata, y = mean.line.conf, col = 3, lwd = 4, lty = 2 );
    #matlines( x = newdata, y = mean.line.pred, col = 2, lwd = 4, lty = 1 );
    abline( mean.line.fit, col = 3, lwd = 4, lty = 1 );
    legend( 'topright', legend = c( paste( 'All Line p =', round( summary( ens.line.fit )$coefficients['dev.ens.mat[, te]','Pr(>|t|)'], 3 ) ), paste( 'Mean Line', round( summary( mean.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 4,3), lwd = 4 );
    }

ens.line.fit = lm( tcr.ens.value ~ dev.ens.mat[,te], na.action = na.exclude );

mean.line.fit = lm( y ~ x, data = data.frame( y = tcr.value, x = dev.ens.mean.mat[,te] ), na.action = na.exclude );
newdata = data.frame( x = seq( 0, max( 1.1 * dev.ens.mean.mat[,te] ), 10 ) )
mean.line.pred = predict( mean.line.fit, newdata = newdata, interval = 'prediction', level = 0.95 );
mean.line.conf = predict( mean.line.fit, newdata = newdata, interval = 'confidence', level = 0.95 );

dev.out.crit = c( mean(dev.ens.mean.mat[,te]) - 3*sd(dev.ens.mean.mat[,te]), mean(dev.ens.mean.mat[,te]) + 3*sd(dev.ens.mean.mat[,te]) );

dev.outlier = NULL;
dev.outlier = which( dev.ens.mean.mat[,te] < dev.out.crit[1] | dev.ens.mean.mat[,te] > dev.out.crit[2] );
outlier.num = length( dev.outlier );
if( outlier.num  > 0 ){
    mean.out.line.fit = lm( y ~ x, data = data.frame( y = tcr.value[-dev.outlier], x = dev.ens.mean.mat[-dev.outlier,te] ), na.action = na.exclude );
    newdata.out = data.frame( x = seq( 0.95 * min( dev.ens.mean.mat[-dev.outlier,te] ), 1.05 * max( dev.ens.mean.mat[-dev.outlier,te] ), 10 ) )
    mean.out.line.pred = predict( mean.out.line.fit, newdata = newdata.out, interval = 'prediction', level = 0.95 );
    mean.out.line.conf = predict( mean.out.line.fit, newdata = newdata.out, interval = 'confidence', level = 0.95 );
}

if( outlier.num > 0 ){
    matplot( x = newdata.out, y = mean.out.line.pred, lwd = 4, lty = 3, col = 'blue', type = 'l', main = paste( 'TCR vs.', test.order[te], 'Deviance for 2m-Temperature\nERA5 and', dataset, scenario, '1950-2014' ),
                                                                                                          #file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions',
                                                                                         xlab = paste( test.order[te], 'Deviance' ), ylab = 'TCR' );
} else {
    matplot( x = newdata, y = mean.line.pred, lwd = 4, lty = 3, col = 3, type = 'l', main = paste( 'TCR vs.', test.order[te], 'Deviance for 2m-Temperature\nERA5 and', dataset, scenario, '1950-2014\n' ),# file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions',
     xlab = paste( test.order[te], 'Deviance' ), ylab = 'TCR' );
}

points( x = dev.ens.mat[,te], y = tcr.ens.value, cex = 2, lwd = 2 );
for( mod in (1:model.num)[-obs.ind] ){
    points( x = dev.ens.mean.mat[mod,te], y = tcr.value[mod], pch = 1, col = 'orange', cex = 2, lwd = 4 );
    if( master.list$dev.list[[mod]]$ens.num == 1 ){
        #points( x = dev.ens.mean.mat[mod,te], y = tcr.value[mod], pch = 1, col = 6, cex = 2, lwd = 4 );
    }
}
if( outlier.num > 0 ){
    for( mod in dev.outlier ){
#for( mod in 1:model.num ){
    #if( master.list$dev.list[[mod]]$ens.num == 1 ){
        #points( x = dev.ens.mean.mat[mod,te], y = tcr.value[mod], pch = 1, col = 2, cex = 2, lwd = 4 )
        #text( x = dev.ens.mean.mat[mod,te], y = tcr.value[mod] - 0.05, labels = names( master.list$dev.list )[mod], cex = 0.5 );
    }
} else{
abline( ens.line.fit, col = 4, lwd = 4, lty = 1 );
matlines( x = newdata, y = mean.line.conf, col = 'darkgreen', lwd = 4, lty = 1 );
matlines( x = newdata, y = mean.line.pred, col = 'sienna4', lwd = 4, lty = 1 );
abline( mean.line.fit, col = 3, lwd = 4, lty = 1 );
}
    
abline( v = crit.ens.mat[1,te], col = 1, lwd = 4 );

    
if( outlier.num > 0 ){
    abline( mean.out.line.fit, col = 'blue', lwd = 4, lty = 1 );
    matlines( x = newdata.out, y = mean.out.line.conf, col = 'blue', lwd = 4, lty = 2 );
    matlines( x = newdata.out, y = mean.out.line.pred, col = 'blue', lwd = 4, lty = 3 );
    #legend( 'topright', legend = c( paste( 'All Line p =', round( summary( ens.line.fit )$coefficients['dev.ens.mat[, te]','Pr(>|t|)'], 3 ) ), paste( 'Mean Line', round( summary( mean.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ), paste( 'Mean Out', round( summary( mean.out.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c('white','white',2), lwd = 4 );
    legend( 'topright', legend = c( 'Simulation Deviance', 'Ensemble Mean Deviance', paste( 'Linear Fit, p-value=', round( summary( mean.out.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 'black', 'orange', 'blue' ), lwd = 4, lty = c(NA, NA, 1), pch = c(1, 1, NA), pt.cex = 2 );
    
} else {
    legend( 'topright', legend = c( paste( 'All Line p =', round( summary( ens.line.fit )$coefficients['dev.ens.mat[, te]','Pr(>|t|)'], 3 ) ), paste( 'Mean Line', round( summary( mean.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c(4,3), lwd = 4 );
}

  
  ens.line.fit = lm( cloud.ens.value ~ dev.ens.mat[,te], na.action = na.exclude );
  
  mean.line.fit = lm( y ~ x, data = data.frame( y = cloud.value, x = dev.ens.mean.mat[,te] ), na.action = na.exclude );
  newdata = data.frame( x = seq( 0, max( 1.1 * dev.ens.mean.mat[,te] ), 10 ) )
  mean.line.pred = predict( mean.line.fit, newdata = newdata, interval = 'prediction', level = 0.95 );
  mean.line.conf = predict( mean.line.fit, newdata = newdata, interval = 'confidence', level = 0.95 );
  
  dev.out.crit = c( mean(dev.ens.mean.mat[,te]) - 3*sd(dev.ens.mean.mat[,te]), mean(dev.ens.mean.mat[,te]) + 3*sd(dev.ens.mean.mat[,te]) );
  
  dev.outlier = NULL;
  dev.outlier = which( dev.ens.mean.mat[,te] < dev.out.crit[1] | dev.ens.mean.mat[,te] > dev.out.crit[2] );
  outlier.num = length( dev.outlier );
  
  if( outlier.num  > 0 ){
    mean.out.line.fit = lm( y ~ x, data = data.frame( y = cloud.value[-dev.outlier], x = dev.ens.mean.mat[-dev.outlier,te] ), na.action = na.exclude );
    newdata.out = data.frame( x = seq( 0.95 * min( dev.ens.mean.mat[-dev.outlier,te] ), 1.05 * max( dev.ens.mean.mat[-dev.outlier,te] ), 10 ) )
    mean.out.line.pred = predict( mean.out.line.fit, newdata = newdata.out, interval = 'prediction', level = 0.95 );
    mean.out.line.conf = predict( mean.out.line.fit, newdata = newdata.out, interval = 'confidence', level = 0.95 );
  }
  
  if( outlier.num > 0 ){
    matplot( x = newdata.out, y = mean.out.line.pred, lwd = 4, lty = 3, col = 'blue', type = 'l', main = paste( 'Cloud Feedback Parameter vs.', test.order[te], 'Deviance for 2m-Temperature\nERA5 and', dataset, scenario, '1950-2014' ), 
             #file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions', 
             xlab = paste( test.order[te], 'Deviance' ), ylab = 'Cloud Feedback Parameter' );
  } else {
    matplot( x = newdata, y = mean.line.pred, lwd = 4, lty = 3, col = 3, type = 'l', main = paste( 'Cloud Feedback vs.', test.order[te], 'Deviance for 2m-Temperature\nERA5 and', dataset, scenario, '1950-2014' ),
             #file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions', 
             xlab = paste( test.order[te], 'Deviance' ), ylab = 'Cloud Feedback Parameter' );
  }
  points( x = dev.ens.mat[,te], y = cloud.ens.value, cex = 2, lwd = 2 );
  
  for( mod in (1:model.num)[-c(dev.outlier,obs.ind)] ){
    points( x = dev.ens.mean.mat[mod,te], y = cloud.value[mod], pch = 1, col = 'orange', cex = 2, lwd = 4 );
    if( master.list$dev.list[[mod]]$ens.num == 1 ){
      #points( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod], pch = 1, col = 6, cex = 2, lwd = 4 )
    }
  }
  if( outlier.num > 0 ){
    for( mod in dev.outlier ){
      #points( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod], pch = 1, col = 2, cex = 2, lwd = 4 );
      #text( x = dev.ens.mean.mat[mod,te], y = ecs.value[mod] - 0.05, labels = names( master.list$dev.list )[mod], cex = 0.5 );
    }
  }
  
  
  abline( v = crit.ens.mat[1,te], col = 1, lwd = 4 );
  if( outlier.num > 0 ){
    abline( mean.out.line.fit, col = 'blue', lwd = 4, lty = 1 );
    matlines( x = newdata.out, y = mean.out.line.conf, col = 'blue', lwd = 4, lty = 2 );
    #matlines( x = newdata.out, y = mean.out.line.pred, col = 2, lwd = 4, lty = 3 );
    #legend( 'topright', legend = c( paste( 'All Line p =', round( summary( ens.line.fit )$coefficients['dev.ens.mat[, te]','Pr(>|t|)'], 3 ) ), paste( 'Mean Line', round( summary( mean.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ), paste( 'Mean Out', round( summary( mean.out.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 'white','white',2), lwd = 4 );
    legend( 'topright', legend = c( 'Simulation Deviance', 'Ensemble Mean Deviance', paste( 'Linear Fit, p-value=', round( summary( mean.out.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 'black', 'orange', 'blue' ), lwd = 4, lty = c(NA, NA, 1), pch = c(1, 1, NA), pt.cex = 2 );
  } else {
    abline( ens.line.fit, col = 4, lwd = 4, lty = 1 );
    matlines( x = newdata, y = mean.line.conf, col = 3, lwd = 4, lty = 2 );
    #matlines( x = newdata, y = mean.line.pred, col = 2, lwd = 4, lty = 1 );
    abline( mean.line.fit, col = 3, lwd = 4, lty = 1 );
    legend( 'topright', legend = c( paste( 'All Line p =', round( summary( ens.line.fit )$coefficients['dev.ens.mat[, te]','Pr(>|t|)'], 3 ) ), paste( 'Mean Line', round( summary( mean.line.fit )$coefficients['x','Pr(>|t|)'], 3 ) ) ), col = c( 4,3), lwd = 4 );
  }
  
  
}


#yl = range( round( crit.ens.mat[1,te], 0 ), round( dev.ens.mean.mat[,te]+1, 0 ) );
yl = c( 0, 1.01 * max( round( crit.ens.mat[1,tnum], 0 ), round( dev.ens.mean.mat[,tnum]+1, 0 ) ) );
descend = rev( ascend )
par(mar = c(5, 8, 4, 2));
#barplot( height = dev.ens.mean.mat[ascend,te], horiz = FALSE, beside = TRUE, ylim = yl, xpd = FALSE, ylab = 'Average Deviance Value', main = paste( 'Ensemble Mean Deviance vs. ERA5 1950-2014\n', file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions', varbl, dataset, scenario ) )
plot( y = 1:(model.num-1), x = dev.ens.mean.mat[descend,tnum], col = 'white', pch = 1, yaxt = "n", xlim = yl, xlab = 'Deviance', ylab = "", main = paste( 'Deviance in Monthly 2m-Temperature\n', dataset, scenario, 'vs. ERA5 1950-2014' ) )# file.suffix, length(master.list$metadata.list$ipcc.region.incl), 'regions',

for( i in (1:model.num)[-obs.ind] ){
  mod = descend[i];
  for( en in 1:master.list$dev.list[[mod]]$ens.num ){
    points( y = i, x = master.list$dev.list[[mod]]$ens.list[[en]]$mod2.list[[obs.ind]]$ens2.list[[1]]$dev.table[tnum,'deviance'], pch = 1, col = 1, cex = 1.5 );
  }
}
#points( y = rep( 1, sum( ens.size.vec) ), x = dev.ens.mat[,length(test.order)], pch = 16, col = 1 );

#arrows( x0 = 1:(model.num-1), y0 = dev.ens.min.mat[ascend,te], y1 = dev.ens.max.mat[ascend,te], length = 0.04, angle = 90, code = 3 );
polygon(c(-2000, crit.ens.mat[1,tnum], crit.ens.mat[1,tnum], -2000), c(-1, -1, model.num+1, model.num+1), col="lightgrey", border="lightgrey");
abline( v = crit.ens.mat[1,tnum], col = 1, lty = 1, lwd = 4 );
#text( y = model.num/2, x = 1.1 * crit.ens.mat[1,te], labels = '5% Significance Threshold' );
text( x = 0.45 * crit.ens.mat[1,tnum], y = 3.8, labels = 'Insignificant\n Deviance' );
text( x = 1.75 * crit.ens.mat[1,tnum], y = 3, labels = 'Significant\nDeviance\np-value<0.05' );
axis( side = 2, at = 1:(model.num-1), labels = modname[descend], las = 2, cex.axis = 0.7 );

dev.off();