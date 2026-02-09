##Jorge Luis Salcedo Orozco
#A01612271

library(viridis)
library(Biostrings)
library(DECIPHER)
library(ade4)
library(seqinr)
library(adegenet)
library(ape)
library(viridis)
library(ggplot2)

##Obtén las secuencias de los genomas de los virus elegidos según la investigación que hayas decidido realizar. 
#Para ello utiliza la función read.GenBank para obtener los genomas directamente del NCBI desde R Studio. Muestra 
#el código empleado para obtenerlos.
nombres <- c("Omicron","Delta","Beta","Alpha","Gamma","Zeta","Eta","AY.122")
covid <- c("OW996240","OX014251","OX008586","OW998408","OX000832","OX001777","OX014268","OW998398")
sequences <- read.GenBank(covid)

##Realiza el alineamiento de los genomas virales y visualiza el resultado de tu alineamiento en tu navegador web. 
#Muestra el código empleado para realizar lo anterior e incluye dos imágenes con el resultado del alineamiento, 
#una de los primeros 150 nucleótidos y otra de los nucleótidos 500 al 650.
write.dna(sequences,file="covid_19_seqs.fasta", format="fasta")
sequencesNotAlign <- readDNAStringSet("covid_19_seqs.fasta", format="fasta")
sequencesNotAlign <- OrientNucleotides(sequencesNotAlign)
sequencesAlign <- AlignSeqs(sequencesNotAlign)
BrowseSeqs(sequencesAlign)

##Genera una matriz de distancia a partir de los genomas alineados. Crea una tabla en escala de grises en la que
#observes de manera visual el resultado de la matriz de distancia e inclúyela en tu reporte. Muestra el código 
#empleado para obtener lo anterior e incluye la matriz de distancia y la tabla que obtuviste.
writeXStringSet(sequencesAlign, file="covid_19SeqAlign.fasta")
virusAligned <- read.alignment("covid_19SeqAlign.fasta",format="fasta")
matriz_distancia <-dist.alignment(virusAligned, matrix="similarity")
temp=as.data.frame(as.matrix(matriz_distancia))
table.paint(temp, cleg = 0, clabel.row = 0.5, clabel.col = 0.5)

##Construye un árbol filogenético a partir de la matriz de distancia obtenida e incluye en el árbol los números
#de accesión de los genomas utilizados, sus nombres comunes o cualquier otra leyenda que te permita indicar la 
#ubicación de cada virus en el árbol. Muestra el código empleado para realizar lo anterior e incluye la imagen del árbol filogenético.
virus_tree <- nj(matriz_distancia)
virus_tree <- ladderize(virus_tree)
plot(virus_tree)
leg <- c("Alpha - OW998408", "AY.122 - OW998398", "Beta - OX008586", "Delta - OX014251", "Eta - OX014268", "Gamma - OX000832", "Omicron - OW996240","Zeta - OX001777")
legend("topright", legend=leg, pch=NA, cex=0.68, bty="n")
