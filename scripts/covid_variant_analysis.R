##Jorge Luis Salcedo Orozco
#A01612271

#PARA LA ELABORACION DE ESTE CODIGO UTILICÉ TANTO LOS ARCHIVOS FASTA DESCARGADOS DE LAS VARIANTES, COMO LA FUNCION 
#READ.GENBANK(), PARA COMPROBAR QUE LOS RESULTADOS FUERAN LOS MISMOS DE AMBAS FORMAS

library(viridis)
library(Biostrings)
library(DECIPHER)
library(ade4)
library(seqinr)
library(adegenet)
library(ape)
library(viridis)
library(ggplot2)

##Obtén las secuencias de los genomas de las variantes de SARS-CoV-2 y otros virus que tu decidas (8-10 genomas en total)
nombres <- c("Omicron","Delta","Beta","Alpha","Gamma","Zeta","Eta","AY.122")
covid <- c("OW996240","OX014251","OX008586","OW998408","OX000832","OX001777","OX014268","OW998398")
sequences <- read.GenBank(covid)
omicron = sequences[[1]]
delta = sequences[[2]]
beta = sequences[[3]]
alpha = sequences[[4]]
gamma = sequences[[5]]
zeta = sequences[[6]]
eta = sequences[[7]]
ay = sequences[[8]]
omicronF <- read.fasta("OMICRON")
deltaF <- read.fasta("DELTA")
betaF <- read.fasta("BETA")
alphaF <- read.fasta("ALPHA")
gammaF <- read.fasta("GAMMA")
zetaF <- read.fasta("ZETA")
etaF <- read.fasta("ETA")
ayF <- read.fasta("AY122")

##Calcula la longitud de las secuencias de cada variante. Muestra el resultado impreso en consola y el código que 
#utilizaste para realizar este punto.
write.dna(sequences,file="covid_19_seqs.fasta", format="fasta")
sequencesNotAlign <- readDNAStringSet("covid_19_seqs.fasta", format="fasta")
sequencesNotAlign <- OrientNucleotides(sequencesNotAlign)
sequencesAlign <- AlignSeqs(sequencesNotAlign)
writeXStringSet(sequencesAlign, file="covid_19SeqAlign.fasta")
virusAligned <- read.alignment("covid_19SeqAlign.fasta",format="fasta")

tamano <- function(s) {
  c=0
  for(i in s){
    c=c+1
  }
  return(c) }

to=tamano(omicron)
td=tamano(delta)
tb=tamano(beta)
ta=tamano(alpha)
tg=tamano(gamma)
tz=tamano(zeta)
te=tamano(eta)
tay=tamano(ay)

#En esta parte, los objetos to, td, tb, etc., fueron creados con las secuencias obtenidas mediante read.GenBank(covid), mientras que omicronF[[1]], deltaF[[1]], etc. vienen de leer los archivos FASTA
#En la consola se puede ver que de ambas formas se obtienen los mismos valores

to
tamano(omicronF[[1]])
td
tamano(deltaF[[1]])
tb
tamano(betaF[[1]])
ta
tamano(alphaF[[1]])
tg
tamano(gammaF[[1]])
tz
tamano(zetaF[[1]])
te
tamano(etaF[[1]])
tay
tamano(ayF[[1]])


cat("longitud de la variante omicron: ",to,"\n")
cat("longitud de la variante delta: ",td,"\n")
cat("longitud de la variante beta: ",tb,"\n")
cat("longitud de la variante alpha: ",ta,"\n")
cat("longitud de la variante gamma: ",tg,"\n")
cat("longitud de la variante zeta: ",tz,"\n")
cat("longitud de la variante eta: ",te,"\n")
cat("longitud de la variante AY.122: ",tay,"\n")

longitudes <- c(to,td,tb,ta,tg,tz,te,tay)
plot(longitudes, type = "b", main = "Longitudes", xlab = "Variante", ylab = "Longitud", axes=TRUE)
axis(1, at = 1:length(longitudes), labels = nombres)

##Calcula la composición de nucleótidos a cada una de las variantes del virus. Muestra el 
#resultado impreso en consola y el código que utilizaste para realizar este punto.
percentage <- function(sq) {
  s=toupper(sq)
  l=(unlist(strsplit(s, ""))) 
  contA=0
  contB=0
  contC=0
  contD=0 
  cont=0 
  for(i in l) {
    if(i=="A"){ 
      contA=contA+1
      cont=cont+1
    }
    else if(i=="T"){ 
      contB=contB+1
      cont=cont+1
    }
    else if(i=="G"){ 
      contC=contC+1
      cont=cont+1
    }
    else if(i=="C"){ 
      contD=contD+1
      cont=cont+1
    }
  }
  cat("A: ",(contA/cont)*100,"%","    = ",contA,"\n") 
  cat("c: ",contD*100/cont,"%","    = ",contD,"\n") 
  cat("G: ",contC*100/cont,"%","    = ",contC,"\n") 
  cat("T: ",contB*100/cont,"%","    = ",contB,"\n")
  cant <- c(contA,contD,contC,contB)
  return(cant)
} 
po=percentage((sequencesAlign[1]))
pd=percentage((sequencesAlign[2]))
pb=percentage((sequencesAlign[3]))
pa=percentage((sequencesAlign[4]))
pg=percentage((sequencesAlign[5]))
pz=percentage((sequencesAlign[6]))
pe=percentage((sequencesAlign[7]))
pay=percentage((sequencesAlign[8]))

#Asi como en la parte anterior, los objetos po, pd, pb, etc., fueron creados con las secuencias obtenidas mediante read.GenBank(covid), mientras que omicronF[[1]], deltaF[[1]], etc. vienen de leer los archivos FASTA
#En la consola se puede ver que de ambas formas se obtienen los mismos valores

po
percentage(omicronF[[1]])
pd
percentage(deltaF[[1]])
pb
percentage(betaF[[1]])
pa
percentage(alphaF[[1]])
pg
percentage(gammaF[[1]])
pz
percentage(zetaF[[1]])
pe
percentage(etaF[[1]])
pay
percentage(ayF[[1]])


mdd <- data.frame(omicron=1:4,delta=1:4, beta=1:4,alpha=1:4,gamma=1:4,zeta=1:4, eta=1:4,AY.122=1:4)
rownames(mdd) <- c("a","c","g","t")
d=percentage(sequencesAlign[1])
mdd[1,1]=d[1]
mdd[2,1]=d[2]
mdd[3,1]=d[3]
mdd[4,1]=d[4]
d=percentage(sequencesAlign[2])
mdd[1,2]=d[1]
mdd[2,2]=d[2]
mdd[3,2]=d[3]
mdd[4,2]=d[4]
d=percentage(sequencesAlign[3])
mdd[1,3]=d[1]
mdd[2,3]=d[2]
mdd[3,3]=d[3]
mdd[4,3]=d[4]
d=percentage(sequencesAlign[4])
mdd[1,4]=d[1]
mdd[2,4]=d[2]
mdd[3,4]=d[3]
mdd[4,4]=d[4]
d=percentage(sequencesAlign[5])
mdd[1,5]=d[1]
mdd[2,5]=d[2]
mdd[3,5]=d[3]
mdd[4,5]=d[4]
d=percentage(sequencesAlign[6])
mdd[1,6]=d[1]
mdd[2,6]=d[2]
mdd[3,6]=d[3]
mdd[4,6]=d[4]
d=percentage(sequencesAlign[7])
mdd[1,7]=d[1]
mdd[2,7]=d[2]
mdd[3,7]=d[3]
mdd[4,7]=d[4]
d=percentage(sequencesAlign[8])
mdd[1,8]=d[1]
mdd[2,8]=d[2]
mdd[3,8]=d[3]
mdd[4,8]=d[4]
nucleotides<- c("a", "c", "g", "t")
colors <- c("blue", "red", "green", "orange")
barplot(as.matrix(mdd[,1:8]), beside = TRUE, legend = rownames(mdd), col = colors,main = "Composición de nucleótidos", xlab = "Variantes", ylab = "Contenido")

##Calcula el %GC de cada variante. Muestra el resultado impreso en consola y el código que utilizaste para realizar este punto.
CG <- function(s) {
  s=toupper(s)
  l=(unlist(strsplit(s, "")))
  contC=0
  cont=0
  for(i in l) {
    if(i=="C"|i=="G"){
      contC=contC+1
      cont=cont+1
    }else if(i=="A"|i=="T"){
      cont=cont+1 
    }
  }
  cat("CG: ",contC*100/cont,"%","\n")
  return(contC*100/cont)
}
CGo=CG((sequencesAlign[1]))
CGd=CG((sequencesAlign[2]))
CGb=CG((sequencesAlign[3]))
CGa=CG((sequencesAlign[4]))
CGg=CG((sequencesAlign[5]))
CGz=CG((sequencesAlign[6]))
CGe=CG((sequencesAlign[7]))
CGAY=CG((sequencesAlign[8]))

#En esta parte tambien, CGo, CGd, CGb, etc., vienen de la funcion read.GenBank(covid), mientras que omicronF[[1]], 
#deltaF[[1]], etc. vienen de leer los archivos FASTA. De ambas formas se obtienen los mismos valores
CGo
CG(omicronF[[1]])
CGd
CG(deltaF[[1]])
CGb
CG(betaF[[1]])
CGa
CG(alphaF[[1]])
CGg
CG(gammaF[[1]])
CGz
CG(zetaF[[1]])
CGe
CG(etaF[[1]])
CGAY
CG(ayF[[1]])

odf <- data.frame(nombres,CG = c(CGo,CGd,CGb,CGa,CGg,CGz,CGe,CGAY),AT= c(100,100,100,100,100,100,100,100))

ggplot(odf, aes(x = nombres)) + geom_bar(aes(y = AT, fill = "AT"), stat = "identity") +geom_bar(aes(y = CG, fill = "CG"), stat = "identity") +scale_fill_manual(values = c("AT" = "blue", "CG" = "black")) +labs(x = "Variante", y = "Porcentaje", fill = " ") +theme_minimal()

##Crea una tabla (marco de datos) en la que se incluya el nombre común de cada virus, el ID 
#(identificador en base de datos) de cada genoma, la longitud y el contenido GC de cada genoma.
#Muestra el resultado impreso en consola y el código que utilizaste para realizar este punto.

dfF <- data.frame(nombres, ID=covid, longitudes,CG = c(CGo,CGd,CGb,CGa,CGg,CGz,CGe,CGAY))
