### Here are the steps I used to create the tree using qiime2-2020.2

#### First, download the latest qiime2-friendly tree derived from GreenGeenes:
`
wget -O "sepp-refs-gg-13-8.qza" "https://data.qiime2.org/2019.10/common/sepp-refs-gg-13-8.qza"
`

#### You'll have to make sure you've put your files in the correct directory and have qiime2 installed and activated.
#### Here's the blurb from the qiime2 library:
The move from OTU-based to sOTU-based analysis, while providing additional resolution, also introduces computational challenges. We demonstrate that one popular method of dealing with sOTUs (building a de novo tree from the short sequences) can provide incorrect results in human gut metagenomic studies and show that phylogenetic placement of the new sequences with SEPP resolves this problem while also yielding other benefits over existing methods.

````` 
qiime fragment-insertion sepp \
	--i-representative-sequences rep-seqs.qza \
	--i-reference-database sepp-refs-gg-13-8.qza \
	--o-tree insertion-tree.qza \
	--o-placements insertion-placements.qza
````` 

#### Export the tree

```
qiime tools export \
	--input-path $PWD/insertion-tree.qza \
	--output-path exported-tree
```

#### Read in the tree and make sure ASV identifiers starting with a numeric have an "X" prepended to match the community data. The "X" get prepended when strings that begin with a number are used for column headings in R. They may have fixed this in the latest R release, but in case you run into this issue, here's how you fix it.

````
root.tree <- read.tree("insertion-tree.nwk")
x <- root.tree$tip.label
x[grepl("^[[:digit:]]", x)] <- paste("X", x[grepl("^[[:digit:]]", x)], sep = "")
root.tree$tip.label <- x
````

#### These are three communities I'm interested in. They are bacterial 16S rRNA paired sequences from the V3-V5 region with an [internal standard](https://www.sciencedirect.com/science/article/abs/pii/S003807171600050X) added, joined using [VSEARCH](https://docs.qiime2.org/2020.2/plugins/available/vsearch/join-pairs/?highlight=join%20pairs), quality-filtered using [q-score-joined](https://docs.qiime2.org/2020.2/tutorials/read-joining/?highlight=quality%20filter), denoised using [deblur](https://docs.qiime2.org/2020.2/plugins/available/deblur/?highlight=deblur) with a trim length of 400, and classified with [classify-sklearn](https://docs.qiime2.org/2020.2/plugins/available/feature-classifier/classify-sklearn/?highlight=feature%20classifier) using a custom classifier trimmed to the V3-V5 hypervariable region.

#### These communities were read into R and corrected relative to the internal standard to allow gene-abundance comparisons  among samples. There was also a lot of data filtering to facilitate robust inferences from the data, but hopefully you can read about that soon in our forthcoming paper.

#### Read in the data and create a single community comprised of all the unique ASVs present (357 samples x 63 ASVs).

````
w3.w3.comm <- read.csv("w3.w3.comm.csv")
w6.w6.comm <- read.csv("w6.w6.comm.csv")
w9.w9.comm <- read.csv("w9.w9.comm.csv")
sub.comm <- can.asv[,unique(c(Bal.Tab.full.w3.imp1$taxa, Bal.Tab.full.w6.imp1$taxa, Bal.Tab.full.w9.imp1$taxa))]
````

#### Subset to include only the samples of interest (each subsample is n = 64).

Here are the samples I'm interested in.

```
w3.rows <- read.csv("w3.rows.csv", row.names = 1, header = T)
w6.rows <- read.csv("w6.rows.csv", row.names = 1, header = T)
w9.rows <- read.csv("w9.rows.csv", row.names = 1, header = T)
```

Now we can subset based on these samples to get our three communities we'll plot later.

```
asv.63.w3 <- sub.comm[w3.rows$x,]
asv.63.w6 <- sub.comm[w6.rows$x,]
asv.63.w9 <- sub.comm[w9.rows$x,]
```


