#CloneMatch.R
#save this script in R format
#to run this in terminal do the following: 
#Rscript CloneMatch.R Tree=/ddnlus/r2762/AML/Input/LE1.all-cell-types.iqtree.tree #CloID=/ddnlus/r2762/AML/Input/Initial/LE1_clusters.tsv.gz #Fasta=/ddnlus/r2762/AML/fasta/LE1.all-cell-types.cellSNP.msa.fasta.gz 2>&1 | tee #LE1_clonematch_log.txt

#2>&1	A program prints two kinds of output: normal messages and error/warning messages. #This sends the errors into the same stream as the normal messages, so both end up in the log. #Without it, errors would show on screen but not be saved.
#|	The pipe: takes everything the left side prints and passes it to the command on the right
#tee LE1_clonematch_log.txt	Shows the output on screen and writes a copy into the file #LE1_clonematch_log.txt, like a T-shaped pipe splitting the flow two ways

#To read the log later:
#bash
#tail -n 20 LE1_clonematch_log.txt    # last 20 lines (where errors usually are)
#less LE1_clonematch_log.txt          # scroll through the whole thing (q to quit)


###Header: purpose, inputs 
#to find the phylogeny annotation that matches both clustering- and cell phylogeny-based annotation


#### Libraries
library(ggtree)
library(ggplot2)
library(dplyr)
library(ape)
library(phangorn)
library(igraph)



#####Command-line arguments 
args <- commandArgs(trailingOnly = TRUE)
CloID <- sub("^CloID=", "", args[grep("^CloID=", args)])
Tree <- sub("^Tree=", "", args[grep("^Tree=", args)])
fasta_file <- sub("^Fasta=", "", args[grep("^Fasta=", args)])
annotation_file <- paste0(Tree,'ConcordanceCellAnno.txt')
annotation_fileAll <- paste0(Tree,'Concordance.txt')
OutFas=paste0(Tree,'ConClone')
OutCellTree=paste0(Tree,'Final')


#####Parameters
FNRls <- c(0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6) #dropouts
FPR <- 0.01 #error
Boo=1000
N_PERM = 100
set.seed(123)
ReferenceName='REFERENCE'

####Functions
#part1 function
test_pair <- function(clone_A,clone_B,states,D,N_PERM) {
  keep <- states %in% c(clone_A, clone_B)
  labs <- states[keep]
  tips <- names(labs)
  nA <- sum(labs == clone_A)
  nB <- sum(labs == clone_B)
  A_tips <- tips[labs == clone_A]
  B_tips <- tips[labs == clone_B]
  observed <- mean(D[A_tips, B_tips])
  
  null <- numeric(N_PERM)
  for (i in seq_len(N_PERM)) {
    perm <- sample(labs)
    A_perm <- tips[perm == clone_A]
    B_perm <- tips[perm == clone_B]
    null[i] <- mean(D[A_perm, B_perm])
  }
  p_value <- (1 + sum(null >= observed)) /
    (N_PERM + 1)
  
  data.frame(
    Clone1 = clone_A,
    Clone2 = clone_B,
    N1 = nA,
    N2 = nB,
    ObservedDistance = observed,
    NullMean = mean(null),
    NullSD = sd(null),
    P = p_value,
    stringsAsFactors = FALSE
  )
}

test_cell<-function(Clade=Clade, D=D){
  CloneLs=unique(Clade$clone_id)
  Head=c('cell_id','clone_id',paste0(rep(CloneLs, each = 2), c("_mean", "_p")),'filter')
  Start='y'
  for (i in rownames(Clade)){
    Cell=Clade[i,1]
    TarClone=Clade[i,2]
    TarCloTips=Clade[Clade$clone_id==TarClone & Clade$cell_id!=Cell,]$cell_id
    TarMeanDis=mean(D[Cell,TarCloTips])
    Res=c(Cell,TarClone)        
    Fil='n'
    for (Clone in CloneLs){
      if (Clone==TarClone){Res=c(Res,TarMeanDis,NA)}else{
        CloTips=Clade[Clade$clone_id==Clone,]$cell_id
        MeanDis=mean(D[Cell,CloTips])
        if (MeanDis<=TarMeanDis){
          Res=c(Res,MeanDis,1)
          Fil='y'
        } else {
          ResT=t.test(D[Cell,TarCloTips],D[Cell,CloTips],alternative = "less")
          P=ResT$p.value
          Res=c(Res,MeanDis,P)
          if (P>0.05){Fil='y'}
        }                
      }
    }    
    Res=c(Res,Fil)    
    names(Res)=Head
    #   Add=data.frame(Res)
    if (Start=='y'){
      All=Res
      Start='n'
    }else{All=rbind(All,Res)}
  }
  return(
    list(
      table = All
    )
  )  
}

#Part2 function
ReadFasSeq <- function(file) {
  lines <- readLines(file, warn = FALSE)
  Start=''
  NameLs=c()
  SeqLs=c()
  for (i in lines){
    if (startsWith(i, ">") == TRUE){
      if (Start=='Yes'){
        NameLs=c(NameLs,Name)
        SeqLs=c(SeqLs,Seq)
      }    
      Name=sub('>','',trimws(i))
      Seq=''
      Start='Yes'
    }else{
      Seq=paste0(Seq,trimws(i))    
    }
  }
  NameLs=c(NameLs,Name)
  SeqLs=c(SeqLs,Seq)
  names(SeqLs)=NameLs
  SeqLs
}
CountNuc <-function(Seqs,Pos){
  Nucpos <- substr(Seqs, Pos, Pos)
  NucC=table(Nucpos)
  NucC
}
MakeMarker <-function(Seq,Pos){
  SeqChar <- strsplit(as.character(Seq), "")[[1]]
  Mark <- SeqChar[Pos]
  Mark
}
SafeBino <- function(x, n, p) {
  if (any(is.na(c(x, n, p))) || n <= 0 || x < 0 || x > n ||
      x != as.integer(x) || n != as.integer(n)) {
    return(NA_real_)
  }
  
  binom.test(x, n, p, alternative = "greater")$p.value
}
GetCount <- function(Tab, Nuc) {
  if (Nuc %in% names(Tab)) as.integer(Tab[[Nuc]]) else 0L
}
MakeMarkerSeq<-function(Sub,CloLs,OutFasFile){
  #Sub=All[which(All$MutationStatus == "Clone_mut"), ]
  Len=length(Sub$combo)
  Combos <- strsplit(Sub$combo[1:Len], "_")
  MutMat <- sapply(CloLs, function(Clo) {
    vapply(Combos, function(Combo) Clo %in% Combo, logical(1))
  })
  SeqDic <- setNames(
    apply(MutMat, 2, function(x) paste0(ifelse(x, "T", "A"), collapse = "")),
    CloLs
  )
  SeqDic <- c(
    REFERENCE = paste(rep("A", Len), collapse = ""),
    SeqDic
  )
  writeLines(
    unlist(Map(
      function(name, seq) c(paste0(">", name), seq),
      names(SeqDic),
      SeqDic
    )),
    OutFasFile
  )
  SeqDic
}
MakeCloneTree<-function(InFasFile,OutTree,ReferenceName,RmTipVec){
  Seq <- read.dna(InFasFile, format = "fasta")
  Seq <- Seq[!rownames(Seq) %in% RmTipVec, , drop = FALSE]
  if (nrow(Seq)>2){
    D <- dist.dna(Seq, model = "N", pairwise.deletion = FALSE)
    Tree <- nj(D)
    Tree <- root(Tree, outgroup = ReferenceName,resolve=TRUE)       
    
    print ('inferring ancestral sequences...')
    datAT <- phyDat(Seq,type = "USER",levels = c("a", "t"),
                    contrast = matrix(c(1, 0,0, 1,1, 1),ncol = 2,byrow = TRUE,dimnames = list(c("a", "t", "?"), c("a", "t"))))
    fit <- pml(Tree, datAT)
    fit <- optim.pml(fit,optEdge = TRUE,optBf = FALSE,optQ = FALSE,optNni = FALSE)
    anc.ml <- ancestral.pml(fit,type = "ml",return = "phyDat")
    AncSeq1=as.character(anc.ml)
    
    # Identify tip and internal node names
    Ntip <- length(fit$tree$tip.label)
    Nnode <- fit$tree$Nnode
    NodeName <- c(
      setNames(fit$tree$tip.label, as.character(seq_len(Ntip))),
      setNames(paste0("Node", seq_len(Nnode)),as.character(Ntip + seq_len(Nnode)))
    )
    # Make mutation map      
    MutationList <- lapply(seq_len(nrow(fit$tree$edge)), function(i) {
      Parent <- NodeName[fit$tree$edge[i, 1]]
      Child <- NodeName[fit$tree$edge[i, 2]]
      P <- AncSeq1[Parent,]
      C <- AncSeq1[Child,]
      Pos <- which(P != C & P %in% c("a", "c", "g", "t") &C %in% c("a", "c", "g", "t"))
      if (length(Pos) == 0) return(NULL)
      data.frame(Parent = Parent,Child = Child,Site = Pos,From = P[Pos],To = C[Pos],Mutation = paste0(P[Pos], Pos, C[Pos]))
    })
    
    MutationTable <- do.call(rbind, MutationList)
    head(MutationTable)
    write.table(MutationTable,file = paste0(OutTree,'_MutMap.txt'),sep = "\t",quote = FALSE,row.names = FALSE,col.names = TRUE)
    
    # Remove bad mutations
    EdgeName <- paste(
      NodeName[as.character(fit$tree$edge[, 1])],
      NodeName[as.character(fit$tree$edge[, 2])],
      sep = "->"
    )
    
    MutationTable$Edge <- paste(
      MutationTable$Parent,
      MutationTable$Child,
      sep = "->"
    )
    
    MutKeep <- MutationTable[
      (
        MutationTable$Child != ReferenceName &
          MutationTable$From == "a" &
          MutationTable$To == "t"
      ) |
        (
          MutationTable$Child == ReferenceName &
            MutationTable$From == "t" &
            MutationTable$To == "a"
        ),
    ]
    
    # Count how many distinct edges contain each mutation position
    SiteEdge <- unique(MutKeep[, c("Site", "Edge")])
    SiteCount <- table(SiteEdge$Site)
    
    # Retain mutations occurring on exactly one edge
    MutKeep <- MutKeep[
      as.character(MutKeep$Site) %in%
        names(SiteCount[SiteCount == 1]),
    ]
    
    # Match mutations to tree edge numbers
    MutKeep$EdgeNumber <- match(MutKeep$Edge, EdgeName)
    
    # Remove unmatched edges, if any
    MutKeep <- MutKeep[!is.na(MutKeep$EdgeNumber), ]
    
    # Prepare edge labels (mutation positions)
    EdgeLabels <- rep("", nrow(fit$tree$edge))
    
    for (i in seq_len(nrow(fit$tree$edge))) {
      Sites <- MutKeep$Site[MutKeep$EdgeNumber == i]
      if (length(Sites) > 0) {
        # EdgeLabels[i] <- paste(Sites, collapse = ",")
        EdgeLabels[i] <- length(Sites)
      }
    }
    if (nrow(Seq)>3){
      BS <- boot.phylo(
        fit$tree,
        Seq,
        function(x) nj(dist.dna(x, model = "N", pairwise.deletion = FALSE)),
        B = Boo
      )
      fit$tree$node.label <- round(100 * BS / Boo) 
      fit$tree$node.label[is.na(fit$tree$node.label)] <- 0
    }
    EdgeLabels[EdgeLabels == ""] <- "0"
    fit$tree$edge.length<-as.numeric(EdgeLabels)
    write.tree(fit$tree, file = paste0(OutTree,".nwk"))
    png(paste0(OutTree,'.png'), width = 2400, height = 1800, res = 300)
    plot.phylo(
      fit$tree,
      type = "phylogram",
      use.edge.length = FALSE,
      show.tip.label = TRUE,
      cex = 0.9,
      no.margin = TRUE
    )
    if (nrow(Seq)>3){
      nodelabels(
        text = fit$tree$node.label,
        node = (Ntip(Tree) + 1):(Ntip(Tree) + Tree$Nnode),
        frame = "none",
        cex = 0.8,
        col = "red",
        adj = c(-0.3, 0.5)
      )
    }  
    
    edgelabels(
      text = EdgeLabels,
      frame = "none",
      cex = 0.8,
      col = "blue",
      adj = c(0.5, -0.5),
      font = 2
    )
    
    dev.off()
    
  }else{
    print ('tree not inferred because the number of clone was <=2')
  }  
}    
CalCloAnnoLogL <- function(CellMarkerMat,RefMarker,AltMarker,SeqDic1,Match,FNR,FPR){
  print ('comparing between marker cell sequences and clone sequences...')
  #    out=c()
  Results=list()
  k=0
  # Start='y'
  for (SeqID in names(CellMarkerMat)) {
    #  if (!(SeqID %in% CloAnnoTa$cell_id)) {
    SeqMark <- CellMarkerMat[SeqID]#MakeMarker(SeqLs[SeqID],PoLs)
    C=1
    SeqCode=c()
    while (C<=Len){
      if (SeqMark[[1]][C]==RefMarker[C]){SeqCode=c(SeqCode,'A')}
      else if (SeqMark[[1]][C]==AltMarker[C]){SeqCode=c(SeqCode,'T')}
      else {SeqCode=c(SeqCode,'-')}
      C=C+1
    }
    CouDic <- lapply(names(SeqDic1), function(SeqID) {
      CloSeq <- SeqDic1[[SeqID]]
      Concat <- paste0(CloSeq, SeqCode)
      table(Concat)
    })
    names(CouDic)=names(SeqDic1)
    In <- do.call(rbind, lapply(names(CouDic), function(ID) {
      Ta <- CouDic[[ID]]
      c(SeqID, ID, Ta[Match])
    }))
    colnames(In)=c('cell_id','clone_id',Match)
    k <- k + 1
    Results[[k]] <- In            
    
  }
  #out=as.data.frame(out)
  out <- as.data.frame(do.call(rbind, Results))
  out[Match] <- lapply(out[Match], function(x) {
    x <- as.numeric(x)
    x[is.na(x)] <- 0
    x
  })
  out$LogL <- 
    #out$TT +#* log(1) +
    out$TA * log(FNR) +
    out$AA * log(1-FPR) +
    out$AT * log(FPR)
  
  out$LogL[is.na(out$LogL)] <- 0
  
  
  out    
}     
TestBestClone<-function(out,cut){
  print ('searching best marker clone sequence for each sequence...')
  BestClone <- do.call(rbind, lapply(
    split(out, out$cell_id),
    function(x) {
      x <- x[order(x$TT, x$LogL, decreasing=TRUE), ]
      
      data.frame(
        cell_id = x$cell_id[1],
        BestClone = x$clone_id[1],
        BestTT = x$TT[1],
        BestTA = x$TA[1],            
        BestAT = x$AT[1],
        SecondClone = x$clone_id[2],
        LR = 2 * (x$LogL[1] - x$LogL[2])
      )
    }
  ))
  
  BestClone$PvalueLR <- pchisq(
    BestClone$LR,
    df=1,
    lower.tail=FALSE
  )
  
  BestClone$FDRLR <- p.adjust(BestClone$PvalueLR, method="BH")
  BestClone$SignificantLR <- BestClone$FDRLR < cut
  BestClone$PoisTTTA <- ppois(
    BestClone$BestTT-1,
    lambda = BestClone$BestTA,
    lower.tail = FALSE
  )
  BestClone$FDRPoiTTTA <- p.adjust(BestClone$PoisTTTA, method="BH")
  BestClone$SignificantPoiTTTA <- BestClone$FDRPoiTTTA < cut
  BestClone$PoisTTAT <- ppois(
    BestClone$BestTT-1,
    lambda = BestClone$BestAT,
    lower.tail = FALSE
  )
  BestClone$FDRPoiTTAT <- p.adjust(BestClone$PoisTTAT, method="BH")
  BestClone$SignificantPoiTTAT <- BestClone$FDRPoiTTAT < cut
  
  Add=BestClone[BestClone$BestTT>2 &BestClone$SignificantLR==TRUE&BestClone$BestTT>=BestClone$BestAT& BestClone$BestTT>=BestClone$BestTA,]
  
  Add=data.frame(cell_id=Add$cell_id,clone_id=Add$BestClone)
  return(list(BestCloneAllTa = BestClone, BestCloneSigTa = Add))
}
CalAgreement2<-function(CloAnnoTa,BestCloneTa,cut,cutWOmiss){
  CloneChange='n'
  A=merge(CloAnnoTa,BestCloneTa,by='cell_id',all.x=TRUE)
  CloLs=unique(A$clone_id.x)
  Acou=table(A$clone_id.x, A$clone_id.y, useNA = "ifany")
  
  AcouNoMiss=table(A$clone_id.x, A$clone_id.y)
  print (Acou)
  if (length(colnames(AcouNoMiss))!=length(CloLs) | length(rownames(AcouNoMiss))!=length(CloLs)){
    
    return(list(Count=as.data.frame.matrix(Acou),ExcCloneOldNewID=CloneChange,AvePro=0.0,AveProM=0.0)) 
  }else{
    
    TotCell=rowSums(Acou)
    B=Acou[,1:length(CloLs)]
    B_norm <- B / rowSums(B)
    B_norm <- as.data.frame.matrix(B_norm)
    MaxIdx <- max.col(as.matrix(B_norm), ties.method = "first")
    
    B_norm$MaxValue <- B_norm[cbind(seq_len(nrow(B_norm)), MaxIdx)]
    B_norm$MaxLabel <- colnames(B_norm)[MaxIdx]
    B_norm$MaxValueWMiss <- apply(B, 1, max) / TotCell
    # if (min(B_norm$MaxValueWMiss)>cutWOmiss & min(B_norm$MaxValue)>cut){
    CloneChange <- data.frame(
      original_clone_id = rownames(B_norm),
      new_clone_id = as.character(B_norm$MaxLabel),
      stringsAsFactors = FALSE
    )
    
    CloneChange <- CloneChange[CloneChange$original_clone_id != CloneChange$new_clone_id, ]
    print (B_norm)
    print ('clone miss annotation')
    print (CloneChange)
    
    return(list(Count=cbind(as.data.frame.matrix(Acou),B_norm),ExcCloneOldNewID=CloneChange,AvePro=mean(B_norm$MaxValue),AveProM=mean(B_norm$MaxValueWMiss))) # UpPro=Res1$AvePro
  }
}
OutPutTable <-function(AllTa,Add,OutFileName){
  AnnoRes=merge(AllTa,Add,by.x="row.names",by.y="cell_id",all.x=TRUE)
  AnnoRes <- AnnoRes[, c("cell_id", "BestClone", "BestTT", "BestTA", "BestAT", "SecondClone", "LR", "PvalueLR", "FDRLR", "clone_id")]
  
  colnames(AnnoRes) <- c(
    "cell_id",
    "Best_Clone",
    "Mutant_Mutant_Count",
    "Mutant_Reference_Count",
    "Reference_Mutant_Count",
    "Second_Best_Clone",
    "Log_Likelihood_Ratio",
    "P_Value",
    "FDR",
    "Predicted_Clone"
  )
  write.table(AnnoRes,file = paste0(OutFileName,paste0('','_Anno.txt')),sep = "\t",quote = FALSE,row.names = FALSE,col.names = TRUE)
  
  
}






######Part 1: tree concordance, clone merging, cell filtering


test_within<-function(Clade=FillInfo, D=D){
  CloneLs=unique(Clade$clone_id)
  
  Start='y'
  Head0=c('clone_id','mean','sd','N_afterFilter')
  for (i in CloneLs){
    CellLs=Clade[Clade$clone_id==i & Clade$filter=='n',]$cell_id
    DisLs <- D[CellLs, CellLs]
    DisLs[lower.tri(DisLs, diag = TRUE)] <- NA
    DisLs <- DisLs[!is.na(DisLs)]
    MeanDis=mean(DisLs)
    SDDis=sd(DisLs)
    Res=c(i,MeanDis,SDDis,length(CellLs))     
    names(Res)=Head0
    if (Start =='y'){
      All=Res
      Start='n'
    }else{All=rbind(All,Res)}
  }    
  Start='y'
  All=data.frame(All)
  CloneLs=All[All$N_afterFilter>100,]$clone_id
  Head=c('clone_id','mean','sd','N_afterFilter',paste0(rep(CloneLs, each = 1), c("_p")),'spread')
  for (TarClone in CloneLs){
    In=c(TarClone,All[All$clone_id==TarClone,]$mean,All[All$clone_id==TarClone,]$sd,All[All$clone_id==TarClone,]$N_afterFilter)
    Spread='y'
    for (AnoClone in CloneLs){
      if (TarClone==AnoClone){ In=c(In,NA)}else{
        if (All[All$clone_id==TarClone,]$mean<=All[All$clone_id==AnoClone,]$mean){
          In=c(In,1)
          Spread='n'
        }else{
          TtestP=Ttest(mean1=All[All$clone_id==TarClone,]$mean,sd1=All[All$clone_id==TarClone,]$sd,n1=All[All$clone_id==TarClone,]$N_afterFilter,mean2=All[All$clone_id==AnoClone,]$mean,sd2=All[All$clone_id==AnoClone,]$sd,n2=All[All$clone_id==AnoClone,]$N_afterFilter)
          In=c(In,TtestP)
          print (TtestP)
          if (TtestP>=0.05){Spread='n'}
        }
      }
    }
    In=c(In,Spread)
    names(In)=Head
    if (Start =='y'){
      All1=In
      Start='n'
    }else{All1=rbind(All1,In)}    
  }    
  return(
    list(
      table = All1
    )
  )  
}

Ttest<-function(mean1,sd1,n1,mean2,sd2,n2){
  mean1 <- as.numeric(mean1)
  sd1   <- as.numeric(sd1)
  n1    <- as.numeric(n1)
  mean2 <- as.numeric(mean2)
  sd2   <- as.numeric(sd2)
  n2    <- as.numeric(n2)
  se <- sqrt(sd1^2 / n1 + sd2^2 / n2)
  t_stat <- (mean1 - mean2) / se
  df <- (sd1^2 / n1 + sd2^2 / n2)^2 /
    ((sd1^2 / n1)^2 / (n1 - 1) +
       (sd2^2 / n2)^2 / (n2 - 1))
  p_value <- 2 * pt(-abs(t_stat), df)
  return (p_value)
}
###main
###Data
# Create a 10-tip tree
#set.seed(123)

#TreeR2 <- rtree(10)

# Give the tips meaningful IDs
#TreeR2$tip.label <- paste0("Tip_", 1:10)

# Define two distinct states
#tip_states2 <- c(
#  Tip_1 = 0,
#  Tip_2 = 0,
#  Tip_3 = 0,
#  Tip_4 = 1,
#  Tip_5 = 1,
#  Tip_6 = 1,
#  Tip_7 = 0,
#  Tip_8 = 1,
#  Tip_9 = 0,
#  Tip_10 = 1
#)


#Dir='/home/esl/Desktop/scRNAphyloData/SPECTRUM/OV003/'
#Tree=paste0(Dir,'MERGED.Ovarian-cancer.fasttree.tree')
#CloID=paste0(Dir,'MERGED.Ovarian-cancer.clones.manifold.tsv.gz')
#####
#Tree='/home/esl/Desktop/scRNAphyloData/Final/AML1per/LE9.all-cell-types.iqtree.tree'
#CloID='/home/esl/Desktop/scRNAphyloData/Final/AML1per/Initial/LE9/LE9/initial/clusters.tsv.gz'

cat("Tree:", Tree, "\n")
cat("CloID:", CloID, "\n")
####
Clade=read.delim(CloID,sep='\t')
#Clade$clone_id[Clade$clone_id %in% c(1, 4)] <- 14 #need to manually merge clones
tip_states=Clade$clone_id
names(tip_states)=Clade$cell_id
TreeR=read.tree(Tree)
TreeR <- root(TreeR, outgroup = "REFERENCE", resolve.root = TRUE)
plot(TreeR, show.tip.label = FALSE)

length(TreeR$tip.label)
length(tip_states)

setdiff(TreeR$tip.label, names(tip_states))   # tips missing states
setdiff(names(tip_states), TreeR$tip.label)   # extra states not in tree
tips_to_drop <- setdiff(TreeR$tip.label, names(tip_states))
TreeR2 <- drop.tip(TreeR, tips_to_drop)

tip_states2 <- tip_states[TreeR2$tip.label]
#OriginalTree=TreeR2


#start
Clade <- data.frame(
  cell_id = TreeR2$tip.label,
  clone_id = as.numeric(tip_states2[TreeR2$tip.label]),
  stringsAsFactors = FALSE
)

#Clade
p=ggtree(TreeR2)
p$data=merge(p$data,Clade ,by.x='label',by.y='cell_id',all.x=TRUE)
head(p$data)
A=p+geom_tippoint(aes(color = as.factor(clone_id)), size = 1) 
ggsave(
  paste0(Tree, ".png"),
  plot = A,
  width = 10,
  height = 10,
  dpi = 300
)


###Concordance test and merge clones
tr <- TreeR2

## Match clone labels to tree tips
states <- tip_states2[tr$tip.label]

stopifnot(all(!is.na(states)))

clones <- sort(unique(states))

cat("Number of tips:", Ntip(tr), "\n")
cat("Number of clones:", length(clones), "\n")
print(table(states))

tr_unweighted <- tr
tr_unweighted$edge.length <- rep(1, nrow(tr_unweighted$edge))

## Number of edges between every pair of tips
D <- cophenetic(tr_unweighted)

pairs <- combn(clones, 2, simplify = FALSE)

results <- do.call(
  rbind,
  lapply(
    pairs,
    function(x) {
      test_pair(
        clone_A = x[1],
        clone_B = x[2],
        states = states,
        D = D,
        N_PERM = N_PERM
      )
    }
  )
)


## Multiple-testing correction

results$FDR <- p.adjust(results$P, method = "BH")

results$Difference=results$ObservedDistance- results$NullMean 
results$Classification <- ifelse(
  results$Difference < 1, "Overlapping",
  ifelse(results$Difference <= 2, "Weak overlap", "Separated")
)
write.table(results,paste0(Tree,'Concordance1.txt'),sep='\t',quote=FALSE,row.names = FALSE)
##merge and cleaning
OverPair=results[results$Classification== "Overlapping",]
pairs <- OverPair[OverPair$Classification == "Overlapping",
                  c("Clone1", "Clone2")]

# Create graph
g <- graph_from_data_frame(
  pairs,
  directed = FALSE
)

# Find connected components
comp <- components(g)

# Create group table
groups <- data.frame(
  Clone = names(comp$membership),
  Group = paste0("Group_", comp$membership)
)

Gls=unique(groups$Group)
for (G in Gls){
  Cls=paste0(groups[groups$Group == G, ]$Clone, collapse = "")
  groups[groups$Group == G, "Group"] <- Cls
  
}
groups <- groups[order(groups$Group, groups$Clone), ]

groups
LineLs=rownames(groups)
for (Line in LineLs){
  C=groups[Line,]$Clone
  G=groups[Line,]$Group
  Clade$clone_id[Clade$clone_id %in% c(C)] <- G #need to manually merge clones
}

p=ggtree(TreeR2)
p$data=merge(p$data,Clade ,by.x='label',by.y='cell_id',all.x=TRUE)
head(p$data)
A=p+geom_tippoint(aes(color = as.factor(clone_id)), size = 1) 
ggsave(
  paste0(Tree, "Merge.png"),
  plot = A,
  width = 10,
  height = 10,
  dpi = 300
)

###Find root clone (before filtering). do not need?
#depth <- node.depth.edgelength(tr_unweighted)
#top30 <- tr_unweighted$tip.label[
#    order(depth[seq_len(Ntip(tr_unweighted))])[1:30]
#]
#RootCells <- Clade[Clade$cell_id %in% top30, ]
#MajorClo=names(which.max(table(RootCells$clone_id)))
#MajorPro=max(table(RootCells$clone_id))/sum(table(RootCells$clone_id))
#if (MajorPro<=0.5){MajorClo='None'}
#print (MajorClo)
#print (MajorPro)

###Clean tree using cell position
resultsC <- test_cell(Clade=Clade, D=D)
FillInfo=data.frame(resultsC$table)
write.table(FillInfo,paste0(Tree,'Concordance.txt'),sep='\t',quote=FALSE,row.names = FALSE)

tips_to_drop=FillInfo[FillInfo$filter=='y',]$cell_id
TreeR3 <- drop.tip(TreeR2, tips_to_drop)
p=ggtree(TreeR3)
p$data=merge(p$data,Clade ,by.x='label',by.y='cell_id',all.x=TRUE)
head(p$data)
A=p+geom_tippoint(aes(color = as.factor(clone_id)), size = 1) 
ggsave(
  paste0(Tree, "Filter.png"),
  plot = A,
  width = 10,
  height = 10,
  dpi = 300
)
Out=data.frame(cell_id=p$data[p$data$isTip==TRUE,]$label,clone_id=p$data[p$data$isTip==TRUE,]$clone_id)
write.table(Out,paste0(Tree,'ConcordanceCellAnno.txt'),sep='\t',quote=FALSE,row.names = FALSE)
write.tree(TreeR3, file = paste0(Tree,'Concordance.nwk'))

##make summary
Original=data.frame(tip_states)
Original$cell_id=row.names(Original)
All=merge(Original,Out,by='cell_id',all.x=TRUE)
Count <- aggregate(cell_id ~ tip_states + clone_id,
                   data = All,
                   FUN = function(x) length(unique(x)))
IncNA <- aggregate(cell_id ~ tip_states,
                   data = All,
                   FUN = function(x) length(unique(x)))
names(IncNA)[2] <- "Include_removed"
Count <- merge(Count, IncNA, by = "tip_states", all.y=TRUE)
names(Count)=c('Original_clone_id','Merged_clone_id','cell_count_FinalTree','cell_count_Original')
write.table(Count,paste0(Tree,'CellCount.txt'),sep='\t',quote=FALSE,row.names = FALSE)

##stop if there are less that 2 clones
n_clones <- length(unique(Out$clone_id))
if (n_clones <2) {
  message("Only ", n_clones, " clone(s) after Part1; Part 2 skipped." )
  quit(save = "no" , status = 0)}
#when run in terminal, quit() stops R run for the samples that have less than 2 clones so that the part 2 doesn’t run
#if the samples have 2 or more clones, this line won’t be run so R will continue to run to part 2




#####Part 2: marker mutations, clone tree, rescue filtered cells 
# Prepare sequences
SeqLs <- ReadFasSeq(fasta_file)
SeqLen=nchar(SeqLs[1])
print ('SNV count')
print (SeqLen)
print ('sequence count in the fasta file')
length(SeqLs)
CloAnnoTa=read.delim(annotation_file)
CloAnno=CloAnnoTa$clone_id
names(CloAnno)=CloAnnoTa$cell_id
print ('sequence count in the annotation file')
length(CloAnno)
Share=intersect(names(SeqLs),names(CloAnno))
SeqLs1=SeqLs[Share]
print ('shared sequence count')
length(SeqLs1)

print ('counting mutant and non-mutant bases...')
CloLs=unique(CloAnno)
CloC=length(CloLs)
print ('clone count')
print (CloC)
A=unlist(lapply(seq_along(CloLs), function(k) combn(CloLs, k, simplify = FALSE)), recursive = FALSE)


RefSeq <- as.character(SeqLs[ReferenceName])

# Precalculate target and outside cell indices for each combination
TarIdx <- lapply(A, function(combo) which(CloAnno %in% combo))
OutIdx <- lapply(TarIdx, function(idx) {
  setdiff(seq_along(CloAnno), idx)
})

# Store results
All <- vector("list", SeqLen * length(A))
k <- 0

for (pos in seq_len(SeqLen)) {
  
  # Extract nucleotides only once per position
  Bases <- substring(SeqLs1, pos, pos)
  RefNuc <- substring(RefSeq, pos, pos)
  
  for (j in seq_along(A)) {
    
    k <- k + 1
    
    # Count nucleotides
    TarCountNuc <- table(Bases[TarIdx[[j]]])
    OutCountNuc <- table(Bases[OutIdx[[j]]])
    
    # Find the most frequent non-reference nucleotide
    Order <- names(sort(TarCountNuc, decreasing = TRUE))
    Candidates <- Order[!Order %in% c(RefNuc, "-")]
    
    if (length(Candidates) == 0) {
      ALT <- NA_character_
    } else {
      ALT <- Candidates[1]
    }
    
    # Initialize results
    InP <- OutP <- NA_real_
    TarAltC <- TarRefC <- OutAltC <- OutRefC <- NA_integer_
    
    if (!is.na(ALT)) {
      
      TarRefC <- GetCount(TarCountNuc, RefNuc)
      OutRefC <- GetCount(OutCountNuc, RefNuc)
      TarAltC <- GetCount(TarCountNuc, ALT)
      OutAltC <- GetCount(OutCountNuc, ALT)
      
      TarN <- TarRefC + TarAltC
      OutN <- OutRefC + OutAltC
      
      if (TarAltC > 0 && OutN > 0 && TarN > 0) {
        PValues <- list()
        for (FNR in FNRls) {
          InP <- pbinom(
            TarAltC - 1,
            size = TarN,
            prob = 1 - FNR,
            lower.tail = FALSE
          )
          OutP <- pbinom(
            OutAltC - 1,
            size = OutN,
            prob = FPR,
            lower.tail = FALSE
          )
          PValues[[paste0("InP_FNR", FNR)]] <- InP
          PValues[[paste0("OutP_FNR", FNR)]] <- OutP
        }
        All[[k]] <- data.frame(
          Position = pos,
          combo = paste(A[[j]], collapse = "_"),
          RefNuc = RefNuc,
          ALT = ALT,
          as.data.frame(PValues),
          TarAltC = TarAltC,
          TarRefC = TarRefC,
          OutAltC = OutAltC,
          OutRefC = OutRefC,
          check.names = FALSE
        )
      }
    }     
  }
}
print ('combining the table...')
All <- do.call(rbind, All)
rownames(All) <- NULL

print ('testing if it is a marker...')
Match=c('TT','T-','TA','AA','AT','A-')    
Cont='y'
GoodFNR=0
PrePro=0
ProProM=0
ExCell=list()
for (FNR in FNRls) {
  if (Cont=='y'){
    print ('FNR')
    print (FNR)
    InCol <- paste0("InP_FNR", FNR)
    OutCol <- paste0("OutP_FNR", FNR)
    
    AdjInCol <- paste0("AdjustedPIn_FNR", FNR)
    AdjOutCol <- paste0("AdjustedPOut_FNR", FNR)
    StatusCol <- paste0("MutationStatus_FNR", FNR)
    
    All[[AdjInCol]] <- p.adjust(All[[InCol]], method = "BH")
    All[[AdjOutCol]] <- p.adjust(All[[OutCol]], method = "BH")
    
    All[[StatusCol]] <- ifelse(
      All[[AdjInCol]] < 0.05 & All[[AdjOutCol]] > 0.05,
      "Clone_mut",
      "No"
    )
    
    
    
    print ('making marker clone sequences...')
    Sub <- All[All[[StatusCol]] == "Clone_mut", ]
    PoLs=as.numeric(Sub$Position)#from 1
    Len=length(PoLs)
    print ('number of bases in a marker')
    print (Len)
    if (Len>=5){
      SeqDic=MakeMarkerSeq(Sub,CloLs,paste0(OutFas,paste0(FNR,'.fasta'))) #clone AT seq
      
      
      print ('testing the quality of markers...')
      
      RefMarker=Sub$RefNuc
      AltMarker=Sub$ALT
      SeqDic1 <- lapply(SeqDic, function(Seq) { #Clone AT seq as matrix
        MakeMarker(Seq, seq(1, Len, 1))
      })
      
      print ('calculating LogL for each clone for each mapped cell...')
      # GoodSeqNameLs=names(CloAnno)
      CellMarkerDic <- lapply(SeqLs1[names(CloAnno)], function(Seq) { #cell marker seq as matrix
        MakeMarker(Seq, PoLs)
      })
      CloGoodCellLogLTa=CalCloAnnoLogL(CellMarkerDic,RefMarker,AltMarker,SeqDic1,Match,FNR,FPR)
      Res=TestBestClone(CloGoodCellLogLTa,0.05)
      BestCloneTaAll=Res$BestCloneAllTa #all ta 
      BestCloneTa=Res$BestCloneSig
      print ('test the agreement between original and inferred clone...')
      Res1=CalAgreement2(CloAnnoTa,Res$BestCloneSig,0,0)
      CountTable=Res1$Count
      ExCell=Res1$ExcCloneOldNewID
      UpPro=Res1$AvePro
      UpProM=Res1$AveProM
      if (PrePro<=UpPro & ProProM<=UpProM){
        PrePro=UpPro
        ProProM=UpProM
        PreCountTable=CountTable
        PreExCell=ExCell
        PreFNR=FNR
        PreAll=All
        PreBestCloneTaAll=BestCloneTaAll 
        PreBestCloneTa=BestCloneTa
        PrePoLs=PoLs
        
      }else{
        print ('good FNR found')
        print (PreFNR)
        Cont='n'
        GoodFNR=PreFNR
      }
    }
  }  
}    
print ('FNR used for removed cell annotation')
print (PrePro)
print (ProProM)
print (PreCountTable)
print (PreExCell)
print (PreFNR)
ExCell=PreExCell
FNR=GoodFNR
print (FNR)

write.table(PreAll,file = paste0(OutFas,paste0('','_LogL.txt')),sep = "\t",quote = FALSE,row.names = FALSE,col.names = TRUE)
print ('making marker clone tree...')  
RmTips=c()
if (nrow(ExCell)>0){
  RmTips=ExCell$original_clone_id
}   
MakeCloneTree(paste0(OutFas,paste0(FNR,'.fasta')),OutFas,ReferenceName,RmTips)
write.table(PreCountTable,file = paste0(OutFas,paste0('','_Count.txt')),sep = "\t",quote = FALSE,row.names = TRUE,col.names = TRUE)
OutPutTable(PreBestCloneTaAll,PreBestCloneTa,OutFas)
writeLines(as.character(PrePoLs), paste0(OutFas,paste0('','_Pos.txt')))


if (Cont=='y'){
  print ('good markers were not found. So, computation is terminated')
}else{
  
  print ('comparing between marker filtered cell sequences and clone sequences...')
  CellMarkerDicFill <- lapply(SeqLs[!names(SeqLs) %in% names(CloAnno)], function(Seq) { #cell marker seq as matrix
    MakeMarker(Seq, PoLs)
  })
  print ('number of filtered cells')
  print (length(CellMarkerDicFill))    
  CloAnnoTaAll=read.delim(annotation_fileAll)
  OriCloAnnoTaFil=CloAnnoTaAll[CloAnnoTaAll$filter=='y',]
  OriCloAnnoFil=OriCloAnnoTaFil$clone_id
  names(OriCloAnnoFil)=OriCloAnnoTaFil$cell_id
  print (length(OriCloAnnoFil))
  if (nrow(ExCell)>0){
    print ('clone annotation error detected')
    write.table(ExCell,file = paste0(OutFas,paste0('','_NewCloneID.txt')),sep = "\t",quote = FALSE,row.names = FALSE,col.names = TRUE)
    print (ExCell)
    ExCellIDs <- names(CloAnno)[CloAnno %in% ExCell$original_clone_id]
    ExCellLs=SeqLs1[ExCellIDs]
    ExCellDicFill <- lapply(ExCellLs, function(Seq) { #cell marker seq as matrix
      MakeMarker(Seq, PoLs)
    })
    print ('number of cells in these clones')
    print (length(ExCellIDs))
    print (length(ExCellLs))
    print (length(ExCellDicFill))
    CellMarkerDicFill <- c(CellMarkerDicFill, ExCellDicFill)
    print ('with filtered cells+reference, second line -reference')
    print (length(CellMarkerDicFill))
    ExCellCloAnnoTa=CloAnno[CloAnno %in% ExCell$original_clone_id]
    OriCloAnnoFil=c(OriCloAnnoFil,ExCellCloAnnoTa)
    OriCloAnnoFil[OriCloAnnoFil == ExCell$original_clone_id] <- ExCell$new_clone_id
    print (length(OriCloAnnoFil))
    #CloAnnoTa$clone_id[CloAnnoTa$clone_id == ExCell$original_clone_id] <- ExCell$new_clone_id
    CloAnnoTa=CloAnnoTa[!CloAnnoTa$clone_id %in% ExCell$original_clone_id, ]
  }
  
  FilCellLogLTa=CalCloAnnoLogL(CellMarkerDicFill,RefMarker,AltMarker,SeqDic1,Match,FNR,FPR)
  Res=TestBestClone(FilCellLogLTa,0.05)
  #Res$BestCloneAllTa #all ta 
  Add=Res$BestCloneSig
  OutPutTable(Res$BestCloneAllTa,Add,OutCellTree)
  
  OriCloAnnoFilTa <- data.frame(
    cell_id = names(OriCloAnnoFil),
    clone_id = as.character(OriCloAnnoFil)
  )
  
  Merged <- merge(Add, OriCloAnnoFilTa, by = "cell_id",
                  all = TRUE, suffixes = c(".Add", ".Ori"))
  print ('compare clone id between original and inferred')            
  print (table(Merged$clone_id.Add,Merged$clone_id.Ori))
  write.table(table(Merged$clone_id.Add,Merged$clone_id.Ori),file = paste0(OutCellTree,paste0('','_Count.txt')),sep = "\t",quote = FALSE,row.names = TRUE,col.names = TRUE)
  MergedAgree <- Merged[
    !is.na(Merged$clone_id.Add) &
      !is.na(Merged$clone_id.Ori) &
      Merged$clone_id.Add == Merged$clone_id.Ori,
  ]
  Add=data.frame(cell_id=MergedAgree$cell_id,clone_id=MergedAgree$clone_id.Add)
  print ('added back')
  print (table(Add$clone_id))
  print ('total number of cells added back')
  print (length(Add$clone_id))
  
  #  Add=data.frame(cell_id=Add$cell_id,clone_id=Add$BestClone)
  Added=rbind(CloAnnoTa,Add)
  write.table(Added,file = paste0(OutCellTree,paste0('','_CellAnno.txt')),sep = "\t",quote = FALSE,row.names = FALSE,col.names = TRUE)
  
  print ('adding back annotated cells to a tree')
  Tree1 <- read.tree(Tree)
  Keep <- intersect(Tree1$tip.label, Added$cell_id)
  Tree2 <- drop.tip(Tree1, setdiff(Tree1$tip.label, Keep))
  write.tree(Tree2, file = paste0(OutCellTree,paste0('','.nwk')))
  p=ggtree(Tree2)
  p$data=merge(p$data,Added ,by.x='label',by.y='cell_id',all.x=TRUE)
  #head(p$data)
  A=p+geom_tippoint(aes(color = as.factor(clone_id)), size = 1) 
  ggsave(
    paste0(OutCellTree,'.png'),
    plot = A,
    width = 10,
    height = 10,
    dpi = 300
  )
}

