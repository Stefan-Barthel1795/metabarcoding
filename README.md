# metabarcoding
R-scripts used to process raw DNA-sequences by demultiplexing (cutadapt), ASV table creation (dada2), table curation (LULU/MUMU), BLAST against databases, table filtering, taxonomy correction, and data visualization

References of used software:
BAE Pipeline: 
https://github.com/jcmcnch/eASV-pipeline-for-515Y-926R/tree/master

ape: 
Paradis E, Schliep K (2019). “ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R.” _Bioinformatics_, *35*, 526-528. doi:10.1093/bioinformatics/bty633

beepr: 
Bååth R (2026). _beepr: Easily Play Notification Sounds on any Platform_. doi:10.32614/CRAN.package.beepr

Biostrings: 
Pagès H, Aboyoun P, Gentleman R, DebRoy S (2026). _Biostrings: Efficient manipulation of biological strings_. R package version 2.80.2, https://bioconductor.org/packages/Biostrings

cutadapt: 
Martin, M., 2011. Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet. journal 17, 10–12.

dada2: 
Callahan, B.J., McMurdie, P.J., Rosen, M.J., Han, A.W., Johnson, A.J.A., Holmes, S.P., 2016. DADA2: High-resolution sample inference from Illumina amplicon data. Nat Methods 13, 581–583. https://doi.org/10.1038/nmeth.3869

data.table:  
Barrett T, Dowle M, Srinivasan A, Gorecki J, Chirico M, Hocking T, Schwendinger B, Krylov I (2026). _data.table: Extension of `data.frame`_.   doi:10.32614/CRAN.package.data.table. R package version 1.18.6.1

dplyr: 
Wickham H, François R, Henry L, Müller K, Vaughan D (2026). _dplyr: A Grammar of Data Manipulation_. doi:10.32614/CRAN.package.dplyr

fastmatch: 
Urbanek S (2026). _fastmatch: Fast 'match()' Function_. doi:10.32614/CRAN.package.fastmatch 

GGally: 
Schloerke B, Cook D, Larmarange J, Briatte F, Marbach M, Thoen E, Elberg A, Crowley J (2026). _GGally: Extension to 'ggplot2'_. doi:10.32614/CRAN.package.GGally

ggcorrplot: 
Kassambara A (2026). _ggcorrplot: Visualization of a Correlation Matrix using 'ggplot2'_. R package version 0.3.0

ggplot2: 
H. Wickham. ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York, 2016.

gplots:  
Warnes G, Bolker B, Bonebakker L, Gentleman R, Huber W, Liaw A, Lumley T, Maechler M, Magnusson A, Moeller S, Schwartz M, Venables B, Galili T (2025). _gplots: Various R Programming Tools for Plotting Data_. doi:10.32614/CRAN.package.gplots

heatmaply: 
Galili, Tal, O'Callaghan, Alan, Sidi, Jonathan, Sievert, Carson (2017). “heatmaply: an R package for creating interactive cluster heatmaps for online publishing.” _Bioinformatics_. doi:10.1093/bioinformatics/btx657 

igraph: 
Csárdi G, Nepusz T (2006). “The igraph software package for complex network research.” _InterJournal_, *Complex Systems*, 1695. <https://igraph.org>.

Antonov M, Csárdi G, Horvát S, Müller K, Nepusz T, Noom D, Salmon M, Traag V, Welles BF, Zanini F (2023). “igraph enables fast and robust network analysis across programming languages.” _arXiv preprint arXiv:2311.10260_. doi:10.48550/arXiv.2311.10260

Csárdi G, Nepusz T, Traag V, Horvát Sz, Zanini F, Noom D, Müller K, Schoch D, Salmon M (2026). _igraph: Network Analysis and Visualization in R_. doi:10.5281/zenodo.7682609 

Matrix:
Bates D, Maechler M, Jagan M (2026). _Matrix: Sparse and Dense Matrix Classes and Methods_. doi:10.32614/CRAN.package.Matrix

mirlyn:
Cameron, E.S., Schmidt, P.J., Tremblay, B.J.-M., Emelko, M.B., Müller, K.M., 2021. Enhancing diversity analysis by repeatedly rarefying next generation sequencing data describing microbial communities. Scientific Reports, 11, https://doi.org/10.1038/s41598-021-01636-1

mumu:
https://github.com/frederic-mahe/mumu

phyloseq:
phyloseq: An R package for reproducible interactive analysis and graphics of microbiome census data. Paul J. McMurdie and Susan Holmes (2013) PLoS ONE 8(4):e61217.

purrr:
Wickham H, Henry L (2026). _purrr: Functional Programming Tools_. doi:10.32614/CRAN.package.purrr

RcppParallel:
Ushey K, Allaire J, Francois R, Vandenbrouck G, Geelnard M, Eddelbuettel D, Intel, UXL Foundation (2026). _RcppParallel: Parallel Programming Tools for   'Rcpp'_. doi:10.32614/CRAN.package.RcppParallel  

readr:
Wickham H, Hester J, Bryan J (2026). _readr: Read Rectangular Text Data_. doi:10.32614/CRAN.package.readr

roperators:
Wiseman B, Nydick S, Jones J (2026). _roperators: Additional Operators to Help You Write Cleaner R Code_. doi:10.32614/CRAN.package.roperators

seqinr:
Charif, D., Lobry, J.R., 2007. SeqinR 1.0-2: a contributed package to the R project for statistical computing devoted to biological sequences retrieval and analysis., in: Bastolla, U., Porto, M., Roman, H.E., Vendruscolo, M. (Eds.), Structural Approaches to Sequence Evolution: Molecules, Networks, Populations, Biological and Medical Physics, Biomedical Engineering. Springer Verlag, New York, pp. 207–232.


ShortRead:
 M. Morgan, S. Anders, M. Lawrence, P. Aboyoun, H. Pag\`es, and R. Gentleman (2009): "ShortRead: a Bioconductor package for input, quality assessment
  and exploration of high-throughput sequence data". Bioinformatics 25:2607-2608.

SpiecEasi:
Kurtz Z, Mueller C, Miraldi E, Bonneau R (2026). _SpiecEasi: Sparse Inverse Covariance for Ecological Statistical Inference_. R package version 2.0.0, https://github.com/zdk123/SpiecEasi

stringr:
Wickham H (2025). _stringr: Simple, Consistent Wrappers for Common String Operations_. doi:10.32614/CRAN.package.stringr

svglite:
Wickham H, Henry L, Pedersen T, Luciani T, Decorde M, Lise V (2025). _svglite: An 'SVG' Graphics Device_. doi:10.32614/CRAN.package.svglite

taxonomizr:
Sherrill-Mix S (2025). _taxonomizr: Functions to Work with NCBI Accessions and Taxonomy_. doi:10.32614/CRAN.package.taxonomizr

tidyverse:
Wickham H, Averick M, Bryan J, Chang W, McGowan LD, François R, Grolemund G, Hayes A, Henry L, Hester J, Kuhn M, Pedersen TL, Miller E, Bache SM,   Müller K, Ooms J, Robinson D, Seidel DP, Spinu V, Takahashi K, Vaughan D, Wilke C, Woo K, Yutani H (2019). “Welcome to the tidyverse.” _Journal of Open   Source Software_, *4*(43), 1686. doi:10.21105/joss.01686

vegan: 
Oksanen J, Simpson G, Blanchet F, Kindt R, Legendre P, Minchin P, O'Hara R, Solymos P, Stevens M, Szoecs E, Wagner H, Bedward M, Bolker B, Borcard D,   Carvalho G, De Caceres M, Durand S, Evangelista H, Hannigan G, Hill M, Lahti L, Martino C, Ouellette M, Ribeiro Cunha E, Smith T, Stier A, Ter Braak C, Weedon J (2026). _vegan: Community Ecology Package_. doi:10.32614/CRAN.package.vegan

VSEARCH:
Rognes, T., Flouri, T., Nichols, B., Quince, C., Mahé, F., 2016. VSEARCH: a versatile open source tool for metagenomics. PeerJ 4, e2584. https://doi.org/10.7717/peerj.2584

webshot2:
Chang W (2025). _webshot2: Take Screenshots of Web Pages_. doi:10.32614/CRAN.package.webshot2

