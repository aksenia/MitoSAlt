#PRINT WARNINGS AS THEY OCCUR SO THEY END UP IN THE RUN LOG NEXT TO THE STEP THAT CAUSED THEM
options(warn=1)

#setup.sh INSTALLS R PACKAGES INTO bin/ OF THE MITOSALT DIRECTORY
script.arg<-grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
script.dir<-if(length(script.arg)==1) dirname(normalizePath(sub("^--file=","",script.arg))) else getwd()
.libPaths(c(file.path(script.dir,"bin"),.libPaths()))

required.packages<-c("plotrix")
missing.packages<-required.packages[!sapply(required.packages,requireNamespace,quietly=TRUE)]
if(length(missing.packages)>0){
    stop("Missing R packages: ",paste(missing.packages,collapse=", "),
         ". Install plotrix from CRAN.",call.=FALSE)
}

#LOAD LIBRARIES
suppressPackageStartupMessages({
    library(plotrix)
})

#EVENTS ARE CALLED BY MitoSAlt.pl (MitoSAlt::Events); THIS SCRIPT ONLY DRAWS THEM
args <- commandArgs(trailingOnly = TRUE)
usage<-"usage: Rscript delplot.R <events file> <MT length> <pdf>"
if(length(args)!=3){stop("delplot.R expects 3 arguments, got ",length(args),"\n",usage,call.=FALSE)}
if(is.na(suppressWarnings(as.numeric(args[2])))){stop("Argument 2 (MT length) must be a number, got '",args[2],"'\n",usage,call.=FALSE)}
if(!file.exists(args[1])){stop("Input file not found: ",args[1]," (argument 1, events file)\n",usage,call.=FALSE)}

eventsfile<-args[1]
mlength<-as.numeric(args[2])
plotfile<-args[3]

#FUNCTION
set.radius<-function(dat=NULL,radius=NULL,radius.diff=NULL,decreasing=NULL){
    dat<-dat[order(dat$delsize,decreasing=decreasing),]
    dat$radius<-1000
    for(i in 1:nrow(dat)){
        if(dat$radius[i]!=1000){next}
        
        start<-dat$start[i]
        end<-dat$end[i]
        deg1<-dat$deg1[i]
        deg2<-dat$deg2[i]
        arc<-ifelse(deg1<deg2,'clk','aclk')
        radius<-radius-radius.diff
        dat$radius[i]<-radius
        
        for(j in 1:nrow(dat)){
            if(dat$radius[j]!=1000){next}
            cstart<-dat$start[j]
            cend<-dat$end[j]
            cdeg1<-dat$deg1[j]
            cdeg2<-dat$deg2[j]
            carc<-ifelse(cdeg1<cdeg2,'clk','aclk')
            
            if(start<cend & end>cstart & arc=='clk' & carc=='clk'){}
            else if((start<cstart | end>cend) & arc=='clk' & carc=='aclk'){}
            else if((cstart<start | cend>end) & arc=='aclk' & carc=='clk'){}
            else if(start<cend & end>cstart & arc=='aclk' & carc=='aclk'){}
            else{
                dat$radius[j]<-radius
                tmp<-dat[dat$radius==radius,]
                accept<-'yes'
                
                for(k in 1:nrow(tmp)){
                    dstart<-tmp$start[k]
                    dend<-tmp$end[k]
                    ddeg1<-tmp$deg1[k]
                    ddeg2<-tmp$deg2[k]
                    darc<-ifelse(ddeg1<ddeg2,'clk','aclk')
                    
                    if(cstart==dstart & cend == dend){next}
                    else if(cstart<dend & cend>dstart & carc=='clk' & darc=='clk'){accept='no'}
                    else if((cstart<dstart | cend>dend) & carc=='clk' & darc=='aclk'){accept='no'}
                    else if((dstart<cstart | dend>cend) & carc=='aclk' & darc=='clk'){accept='no'}
                    else if(cstart<dend & cend>dstart & carc=='aclk' & darc=='aclk'){accept='no'}
                }
                if(accept=='no'){dat$radius[j]<-1000}
            }
        }
    }
    dat
}

#SET COLOURS
reds<-colorRampPalette(c('lavenderblush','lightpink','lightcoral','indianred','firebrick','#2C0E10FF'),space="rgb")
blues<-colorRampPalette(c('lightcyan','lightblue1','lightskyblue','royalblue','navyblue','#0f0e2cf0'),space="rgb")

#SET COLOUR KEY
dat.col<-data.frame(value=1:10000/100,value.log=log(1:10000/100))
dat.col$del.col<-blues(1000)[cut(dat.col$value.log,breaks = 1000)]
dat.col$dup.col<-reds(1000)[cut(dat.col$value.log,breaks = 1000)]
dat.del.col<-data.frame(value=dat.col$value,col=dat.col$del.col)
dat.dup.col<-data.frame(value=dat.col$value,col=dat.col$dup.col)

#UPLOAD EVENTS: BREAKPOINT MEDIANS BEFORE THE D-LOOP SWAP
ev<-read.delim(eventsfile,stringsAsFactors=F)
dat<-data.frame(chr="MT",start=ev$del.start.median,end=ev$del.end.median,value=ev$heteroplasmy,dloop=ev$dloop,delsize=ev$del.size,final.event=ev$final.event)

#ADD DEGREES
dat$deg1<-90+(358*dat$start/mlength)
dat$deg2<-90+(358*dat$end/mlength)
if(nrow(dat[dat$dloop=='no' & dat$final.event=='dup',])>0){dat[dat$dloop=='no' & dat$final.event=='dup',]$deg1<-360+dat[dat$dloop=='no' & dat$final.event=='dup',]$deg1}

#SPLIT PREDICTED DELETIONS/DUPLICATIONS AND ADD COLORS
dat1<-dat[dat$final.event=='del',]
dat2<-dat[dat$final.event=='dup',]
if(nrow(dat2)>0){dat2$delsize<-mlength-dat2$delsize}
#THE COLOUR TABLE STARTS AT 0.01: SMALLER EVENTS TAKE ITS FIRST COLOUR INSTEAD OF BEING DROPPED FROM THE PLOT

if(nrow(dat1)>0){
    dat1$value<-pmax(round(dat1$value,2),0.01)
    dat1<-merge(dat1,dat.del.col,by='value')
    dat1$col<-as.character(dat1$col)
}
if(nrow(dat2)>0){
    dat2$value<-pmax(round(dat2$value,2),0.01)
    dat2<-merge(dat2,dat.dup.col,by='value')
    dat2$col<-as.character(dat2$col)
}

dat<-rbind(dat1,dat2)

#GET PLOTTING PARAMETERS
if(nrow(dat)<=100){
    radius.diff<-4
    lwd.arc<-1.5
} else if (nrow(dat)>100 & nrow(dat)<=250){
    radius.diff<-2
    lwd.arc<-0.5
} else if (nrow(dat)>250 & nrow(dat)<=400){
    radius.diff<-1
    lwd.arc<-0.2
} else if (nrow(dat)>400 & nrow(dat)<=800){
    radius.diff<-0.5
    lwd.arc<-0.1
} else if (nrow(dat)>800){
    radius.diff<-0.2
    lwd.arc<-0.05
}

#ASSIGN RADII TO DELETIONS/DUPLICATIONS TRYING TO FIT NON OVERLAPPING ONES IN THE SAME LEVEL AND KEEPING THE LARGEST ONES NEAR THE PERIPHERY
dat<-set.radius(dat,400,radius.diff,T)

#BUILD MT AXIS
mt.axis<-data.frame(name=0:floor(mlength/1000),position=seq(0,mlength,1000))
mt.axis$deg.axis<-90+(358*mt.axis$position/mlength)
mt.axis$name<-as.character(mt.axis$name)

#PLOT DELETIONS/DUPLICATIONS
pdf(plotfile)
par(mar=c(1,1,1,1),xpd=TRUE)
plot(c(1,800),c(1,800),type="n",axes=FALSE,xlab="",ylab="",main="")
draw.circle(400,400,410,lwd=3,border="gray50")
for(i in 1:nrow(mt.axis)){
    draw.radial.line(410, 415, center=c(400,400),deg=mt.axis$deg.axis[i],col="gray40")
    radialtext(mt.axis$name[i], center=c(400,400),deg=mt.axis$deg.axis[i],start=416,nice=T,col="gray30")
}
with(dat[order(dat$value),],draw.arc(400,400,radius,deg1=deg1,deg2=deg2, lwd=lwd.arc,col=col))

invisible(dev.off())
