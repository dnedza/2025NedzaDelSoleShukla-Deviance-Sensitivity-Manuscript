deviance.AnyAR.FixNoise = function(ts1,ts2,date1,date2,f1.ts,f2.ts,
							   ntime1,ntime2,nens1,nens2,nspace,nfor,forcing.names,p.order,nharm,
                               mperiod=1,alpha=0.05,monte.carlo=FALSE,test.order.call=NA,lag.lbtest=10) {
### COMPUTE EQUALITY OF VARX(P) CYCLOSTATIONARY MODELS
### INPUT:
###		TS1   [NTIME1,NENS1,NSPACE]: TIME SERIES ARRAY 1
###     TS2   [NTIME2,NENS2,NSPACE]: TIME SERIES ARRAY 2 (MUST HAVE SAME SPATIAL DIMENSION AS TS1)
###     DATE1 [NTIME1,NENS1]: DATES FOR TIME SERIES 1
###		DATE2 [NTIME2,NENS2]: DATES FOR TIME SERIES 2
###		F1.TS [NTIME1,NENS1,NFOR]: FORCING FOR TIME SERIES 1
###		F2.TS [NTIME2,NENS2,NFOR]: FORCING FOR TIME SERIES 2
###		NFOR: NUMBER OF FORCINGS; SET TO 0 TO IGNORE FORCINGS
###     FORCING.NAMES[NFOR]
###     P.ORDER: ORDER OF THE VAR MODEL (can be 0)
###     NHARM: NUMBER OF HARMONICS (can be 0)
###		MPERIOD: PERIOD OF CYCLOSTATIONARY CYCLE (1 FOR STATIONARY [DEFAULT]; 12 FOR MONTHLY CYCLOSTATIONARY)
###		ALPHA: SIGNIFICANCE LEVEL
###		MONTE.CARLO: =TRUE TO COMPUTE SIGNIFICANCE THRESHOLDS BY MONTE CARLO, =FALSE TO SKIP
###		TEST.ORDER.CALL: ORDER OF THE TESTS FOR EQUALITY.  DEFAULT: NOISE, AR, CYCLE, FORCING, INTERCEPT
### OUTPUT:
### COMMENTS:
###		1) MONTE CARLO: ONLY ONE CALL NECESSARY IF TIME-SPACE DIMENSION NEVER CHANGE BETWEEN CALLS
###		2) THE FORCING AND DATA TIME SERIES ARE ALIGNED IN TIME AND THUS NEED ONLY ONE TIME ARRAY
###		3) TS1 AND TS2 SHOULD BE TEMPORALLY SEQUENTIAL IN FIRST INDEX; 2ND INDEX IS UNCONSTRAINED
###		4) TO CREATE MONTHLY TIME SERIES OF LENGTH NTOT: date1 = start.date %m+% months(1:ntot-1)
###		5) THE NOISE VARIANCE IS ASSUMED TO BE STATIONARY; ONLY THE AR-COEFFICIENTS DEPEND ON PHASE

alpha.extra   = alpha * c(1,1/5)

######################################################
########## CHECK DIMENSIONS ARE CONSISTENT WITH EXPECTATIONS
######################################################
if (length(ts1)  != ntime1 * nens1 * nspace) stop('ts1 incorrectly dimensioned')
if (length(ts2)  != ntime2 * nens2 * nspace) stop('ts2 incorrectly dimensioned')

default.order   = c('noise','ar','cycle','forcing','intercept') 
if (any(is.na(test.order.call))) {test.order.call = default.order; test.order.all = default.order}
if (length(setdiff(test.order.call, default.order)) > 0) stop(paste('test.order.call contains unrecognized items; items should be',paste(default.order,collapse=', ')))
if (test.order.call[1] != 'noise') stop('this function assumes equality of variance is tested first')
test.order.all = c(test.order.call,setdiff(default.order,test.order.call))



##############################################################################
########## CHECK TEST.ORDER EXCLUDES ITEM WHEN (ORDER, NHARM, NFOR) EQUAL 0
#############################################################################
for (n in 1:length(test.order.call)) {
	if (test.order.call[n] == 'ar'      & p.order == 0) stop('remove ar from test.order.call if p.order = 0')
	if (test.order.call[n] == 'cycle'   & nharm == 0  ) stop('remove cycle from test.order.call if nharm = 0')
	if (test.order.call[n] == 'forcing' & nfor == 0   ) stop('remove forcing from test.order.call if nfor = 0')
	if (test.order.call[n] == 'forcing' & nfor > 0) {
		if (nfor          != length(forcing.names)) stop('nfor inconsistent with forcing.names')
		if (length(f1.ts) != ntime1 * nens1 * nfor) stop('f1.ts incorrectly dimensioned')
		if (length(f2.ts) != ntime2 * nens2 * nfor) stop('f2.ts incorrectly dimensioned')
	}
}


######################################################
########## SET UP TIME SERIES MATRICES
######################################################
xy1  = timeseries2VARX.cyclo(ts1,date1,f1.ts,ntime1,nens1,nspace,nfor,forcing.names,p.order,nharm,mperiod)
xy2  = timeseries2VARX.cyclo(ts2,date2,f2.ts,ntime2,nens2,nspace,nfor,forcing.names,p.order,nharm,mperiod)

######################################################
########## SET UP BREAK POINTS AND DEVIANCE LABELS
######################################################
xmat1         = NULL
xmat2         = NULL
dev.row.names = 'D[0:1] Noise'
x.break       = NULL
step          = 0
for (n in 1:length(test.order.all)) {
	if (test.order.all[n] == 'ar' & p.order > 0) {
		step          = step+1
		dev.row.names = c(dev.row.names,paste('D[',step,':',step+1,'] AR',sep=''))
		xmat1         = cbind(xmat1,xy1$x.ar)
		xmat2         = cbind(xmat2,xy2$x.ar)
		x.break       = c(x.break,dim(as.matrix(xy1$x.ar))[2])
	}
	if (test.order.all[n] == 'cycle' & nharm > 0) {
		step          = step+1
		dev.row.names = c(dev.row.names,paste('D[',step,':',step+1,'] Cycle',sep=''))	
		xmat1         = cbind(xmat1,xy1$x.cyc)
		xmat2         = cbind(xmat2,xy2$x.cyc)
		x.break       = c(x.break,dim(as.matrix(xy1$x.cyc))[2])
	}
	if (test.order.all[n] == 'forcing' & nfor > 0) {
		step          = step+1
		dev.row.names = c(dev.row.names,paste('D[',step,':',step+1,'] Forcing',sep=''))
		xmat1         = cbind(xmat1,xy1$x.for)
		xmat2         = cbind(xmat2,xy2$x.for)
		x.break       = c(x.break,dim(as.matrix(xy1$x.for))[2])
	}
	if (test.order.all[n] == 'intercept') {
		step          = step+1
		dev.row.names = c(dev.row.names,paste('D[',step,':',step+1,'] Intercept',sep=''))		
		xmat1         = cbind(xmat1,xy1$x.int)
		xmat2         = cbind(xmat2,xy2$x.int)
		x.break       = c(x.break,1)
	}
}

#### ELIMINATE TERMS THAT WERE NOT REQUESTED TO BE COMPARED
ntest = length(test.order.all)
ncall = length(test.order.call)
if (ncall < ntest) {
	ncut          = ntest - ncall
	x.break       = x.break[-c(length(x.break) - 1:ncut + 1)]
	dev.row.names = dev.row.names[-c(length(dev.row.names) - 1:ncut + 1)]
} else if (ncall > ntest) stop('test.order contains unrecognized items 2')

dev.row.names = c(dev.row.names,paste('D[0:',length(dev.row.names),'] Total',sep=''))


######################################################
########## PERFORM DIFFERENCE-IN-REGRESSION PARAMETER TEST
######################################################
nest.list = diff.regression.nested.mult(xy1$y.lhs,xy2$y.lhs,xmat1,xmat2,
            x.break = x.break, alpha = alpha, alpha.extra = alpha.extra,
            monte.carlo = monte.carlo)

rownames(nest.list$dev.table)       = dev.row.names
rownames(nest.list$dev.table.extra) = dev.row.names

diagnose.list = 'no diagnosis '
nest.list$diagnose.list = diagnose.list

###### PORTMANTAU TEST
lbtest1 = LjungBox(residuals(nest.list$lm1),lags=lag.lbtest,order=p.order)
lbtest2 = LjungBox(residuals(nest.list$lm2),lags=lag.lbtest,order=p.order)
nest.list$lbtest1 = lbtest1
nest.list$lbtest2 = lbtest2

###### MIC (WHICH REQUIRES REMOVING THE INTERCEPT)
n.int  = which(colnames(xmat1) == 'intercept')
if (length(n.int) != 1) stop('cannot find intercept in xmat1')
if (colnames(xmat1)[n.int] != colnames(xmat2)[n.int]) stop('xmat2 has interecept in unexpected column')
mic1   = mic.master(xmat1[,-n.int],xy1$y.lhs,dim(xmat1)[1],alpha)
mic2   = mic.master(xmat2[,-n.int],xy2$y.lhs,dim(xmat2)[1],alpha)
nest.list$mic1 = mic1
nest.list$mic2 = mic2

#######
            
nest.list


}