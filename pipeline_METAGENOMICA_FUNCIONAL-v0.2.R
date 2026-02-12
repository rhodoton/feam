#Análisis estadístico de metagenomas funcionales secuenciados mediante ONT
#y ensamblados con sqm_longreads.pl (SqueezeMeta)
#
#Febrero_2026
#
#____Correr el script en un directorio que contenga los siguientes archivos:
#muestra/barcode.fastq.kegg
#muestra/barcode.fastq.fun3.blastx.tax.wranks
#
#__contar también con el archivo *.stats, que en su línea 18 contiene el
#__número total de ORFs identificados



# ==============================================================================
# CONFIGURACIÓN DE METAGENÓMICA: LIBRERÍAS, TAXONOMÍA Y RUTAS METABÓLICAS
# ==============================================================================

# 1. Gestión de librerías ------------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  dplyr, ggplot2, ggthemes, stringr, readr, 
  tidyr, cowplot, glue, purrr, combinat, tidyverse
)

# 2. Vectores de Colores (Phylums) ----------------------------------------------
phylums <- c(
  "Acidobacteriota"               = "#e41a1c", "Actinomycetota"               = "#377eb8", 
  "Alphaproteobacteria"           = "#a65628", "Archaea"                       = "#ed969eff", 
  "Armatimonadota"                = "#4daf4a", "Arthropoda"                    = "#ffdf7eff", 
  "Ascomycota"                    = "#fd7e14ff", "Ascomycota;Candelariomycetes"  = "#86cfdaff", 
  "Ascomycota;Dothideomycetes"    = "#5a9cfeff", "Ascomycota;Eurotiomycetes"      = "#975cf6ff", 
  "Ascomycota;Lecanoromycetes"    = "#a6d854",   "Ascomycota;Leotiomycetes"      = "#e77681ff", 
  "Ascomycota;Saccharomycetes"    = "#fea75fff", "Ascomycota;Sordariomycetes"    = "#ffd556ff", 
  "Bacillota"                     = "#6dc381ff", "Bacteria"                      = "#67dab8ff", 
  "Bacteroidota"                  = "#984ea3",   "Basidiomycota"                 = "#3485fdff", 
  "Bdellovibrionota"              = "#7e36f4ff", "Betaproteobacteria"            = "#dd5498ff", 
  "Bryophyta"                     = "#e25563ff", "Campylobacterota"              = "#fd933aff", 
  "Candidatus Dormiibacterota"    = "#ffcb2fff", "Vulcanimicrobiota"             = "#66c2a5", 
  "Candidatus Rokubacteria"       = "#44d2a8ff", "Candidatus Saccharibacteria"   = "#3cb1c3ff", 
  "Candidatus Troglogloeales"     = "#0d6efdff", "Chloroflexota"                 = "#ff7f00", 
  "Chlorophyta"                   = "#d63384ff", "Cnidaria"                      = "#dc3545ff", 
  "Cyanobacteriota"               = "#8fd19eff", "Deinococcota"                  = "#ffc107ff", 
  "Deltaproteobacteria"           = "#28a745ff", "Dinophyceae"                   = "#20c997ff", 
  "Eukaryota"                     = "#17a2b8ff", "Eumetazoa"                     = "#0b5cd5ff", 
  "Fungi"                         = "#560dcbff", "Gammaproteobacteria"           = "#b42b6fff", 
  "Gemmatimonadota"               = "#b92d3aff", "Lentisphaerota"                = "#d56a11ff", 
  "Myxococcota"                   = "#d6a206ff", "Nematoda"                      = "#228c3aff", 
  "Planctomycetota"               = "#ffff33",   "Pseudomonadota"                = "#13889bff", 
  "Spermatophyta"                 = "#094bacff", "Streptophyta"                  = "#450ba5ff", 
  "Tardigrada"                    = "#92235aff", "Thermodesulfobacteriota"       = "#96242fff", 
  "Thermomicrobiota"              = "#ac560eff", "Unclassified"                  = "#f781bf", 
  "Verrucomicrobiota"             = "#999999",   "zz"                            = "#ffffff"
)

paleta_manual <- c(
  "#e41a1c", "#377eb8", "#a65628", "#ed969eff", "#4daf4a", "#ffdf7eff", 
  "#fd7e14ff", "#86cfdaff", "#5a9cfeff", "#975cf6ff", "#a6d854", "#e77681ff", 
  "#fea75fff", "#ffd556ff", "#6dc381ff", "#67dab8ff", "#984ea3", "#3485fdff", 
  "#7e36f4ff", "#dd5498ff", "#e25563ff", "#fd933aff", "#ffcb2fff", "#66c2a5", 
  "#44d2a8ff", "#3cb1c3ff", "#0d6efdff", "#ff7f00", "#d63384ff", "#dc3545ff", 
  "#8fd19eff", "#ffc107ff", "#28a745ff", "#20c997ff", "#17a2b8ff", "#0b5cd5ff", 
  "#560dcbff", "#b42b6fff", "#b92d3aff", "#d56a11ff", "#d6a206ff", "#228c3aff", 
  "#ffff33", "#13889bff", "#094bacff", "#450ba5ff", "#92235aff", "#96242fff", 
  "#ac560eff", "#f781bf", "#999999", "#1d1d1d", "#adff2f", "#7fffd4", 
  "#ff1493", "#000080", "#8b4513", "#00ff00", "#ffd700", "#4b0082", 
  "#00ffff", "#fa8072", "#bc8f8f", "#4682b4", "#556b2f"
)

taxons <- c(
  "_Alphaproteobacteria"      = "Alphaproteobacteria",      "_Betaproteobacteria"       = "Betaproteobacteria",
  "_Gammaproteobacteria"      = "Gammaproteobacteria",      "_Deltaproteobacteria"      = "Deltaproteobacteria",
  "_Pseudomonadota"           = "Pseudomonadota",           "_Acidobacteriota"          = "Acidobacteriota", 
  "_Actinomycetota"           = "Actinomycetota",           "_Armatimonadota"           = "Armatimonadota", 
  "_Arthropoda"               = "Arthropoda",               "_Candelariomycetes"        = "Ascomycota;Candelariomycetes",
  "_Dothideomycetes"          = "Ascomycota;Dothideomycetes", "_Eurotiomycetes"          = "Ascomycota;Eurotiomycetes",
  "_Lecanoromycetes"          = "Ascomycota;Lecanoromycetes", "_Leotiomycetes"           = "Ascomycota;Leotiomycetes",
  ":Saccharomycetes"          = "Ascomycota;Saccharomycetes", "_Sordariomycetes"         = "Ascomycota;Sordariomycetes",
  "Ascomycota"                = "Ascomycota",               "_Bacilllota"               = "Bacillota", 
  "_Bacteroidota"             = "Bacteroidota",             "_Basidiomycota"            = "Basidiomycota",
  "_Bdellovibrionota"         = "Bdellovibrionota",         "_Bryophyta"                = "Bryophyta", 
  "_Campylobacterota"         = "Campylobacterota",         "Dormiibacterota"           = "Candidatus Dormiibacterota", 
  "Candidatus Eremiobacterota" = "Vulcanimicrobiota",        "Candidatus Rokubacteria"   = "Candidatus Rokubacteria", 
  "Candidatus Saccharibacteria" = "Candidatus Saccharibacteria", "Candidatus Troglogloeales" = "Candidatus Troglogloeales", 
  "_Chloroflexota"            = "Chloroflexota",            "_Chlorophyta"              = "Chlorophyta", 
  "_Cnidaria"                 = "Cnidaria",                 "_Cyanobacteriota"          = "Cyanobacteriota",
  "_Deinococcus"              = "Deinococcota",             "_Dinophyceae"              = "Dinophyceae", 
  "_Eumetazoa"                = "Eumetazoa",                "_Gemmatimonadota"          = "Gemmatimonadota", 
  "_Lentisphaerota"           = "Lentisphaerota",           "_Myxococcota"              = "Myxococcota",
  "_Nematoda"                 = "Nematoda",                 "_Planctomycetota"          = "Planctomycetota", 
  "_Spermatophyta"            = "Spermatophyta",            "_Streptophyta"             = "Streptophyta", 
  "_Tardigrada"               = "Tardigrada",               "_Thermodesulfobacteriota"  = "Thermodesulfobacteriota",
  "_Thermomicrobiota"         = "Thermomicrobiota",         "_Verrucomicrobiota"        = "Verrucomicrobiota", 
  "_Archaea"                  = "Archaea",                  "_Bacteria"                 = "Bacteria", 
  "_Fungi"                    = "Fungi",                    "_Eukaryota"                = "Eukaryota"
)

# 3. Diccionario KEGG (IDs) ----------------------------------------------------
keggs <- c(
  "K03704", "K00259", "K08305", "K00059", "K00232", "K00507", "K01782", "K01825", 
  "K03921", "K07513", "K10258", "K19777", "K14205", "K04065", "K04064", "K04063", 
  "K04062", "K03648", "K03649", "K21929", "K01247", "K13529", "K03652", "K03575", 
  "K01246", "K10563", "K05522", "K10773", "K01142", "K01151", "K05982", "K07462", 
  "K02335", "K01972", "K03723", "K03701", "K03702", "K03703", "K03657", "K03555", 
  "K07456", "K03572", "K03573", "K01141", "K10857", "K03601", "K03602", "K03111", 
  "K02337", "K03763", "K02338", "K02339", "K02340", "K02341", "K02342", "K02343", 
  "K02344", "K02345", "K06223", "K03582", "K03583", "K03581", "K03553", "K03629", 
  "K03584", "K06187", "K03550", "K03551", "K01159", "K03655", "K04066", "K02686", 
  "K04067", "K02317", "K10979", "K01971", "K04564", "K04565", "K03781", "K03782", 
  "K00855", "K01601", "K01602", "K28504", "K10945", "K10946", "K02256", "K02262", 
  "K02274", "K02276", "K00174", "K00175", "K00244", "K01648", "K03518", "K03519", 
  "K03520", "K00016", "K00400", "K03385", "K00362", "K00363", "K00366", "K00376", 
  "K04561", "K00368", "K00370", "K00371", "K02567", "K02568", "K00374", "K00265", 
  "K00284", "K00360", "K00367", "K00372", "K01915", "K02586", "K02588", "K02591", 
  "K00260", "K00261", "K00262", "K00860", "K00955", "K00956", "K00957", "K00958", 
  "K00394", "K11180", "K00456", "K01011", "K00380", "K00381", "K00390", "K00392", 
  "K08352", "K00335", "K05299", "K02297", "K00425", "K02111", "K00184", "K04641", 
  "K00437", "K18008", "K17218", "K01991", "K16081", "K19295", "K03819", "K03818", 
  "K16710", "K10107", "K19419", "K19420", "K00692", "K09691", "K07091", "K11720", 
  "K11719", "K13281", "K03695", "K04043", "K03686", "K04079", "K03771", "K06861", 
  "K03101", "K02849", "K10112", "K03586", "K05515", "K05837", "K03588", "K00841", 
  "K06324", "K03283", "K10237", "K10238", "K21575", "K01546", "K01547", "K01548", 
  "K03316", "K03499", "K03498", "K11747", "K11745", "K09823", "K03671", "K00384", 
  "K15974", "K00185", "K08929", "K08225", "K02362", "K06281", "K06282", "K01996",
  "K01997", "K01998", "K01999", "K02033", "K02034", "K02035", "K04250", "K15231",
  "K14138", "K00537", "K16950", "K00198", "K17229", "K20934", "K00399", "K15864",
  "K10944", "K02689", "K02703", "K00234", "K12527", "K00026"
)

# 4. Diccionario Abreviaturas --------------------------------------------------
abbrevs <- c(
  "K03704" = "cspA", "K00259" = "ald",  "K08305" = "AFGP", "K00059" = "fabG", 
  "K00232" = "ACOX", "K00507" = "SCD",  "K01782" = "fadJ", "K01825" = "fadB", 
  "K03921" = "FAB2", "K07513" = "ACAA1", "K10258" = "TER",  "K19777" = "hdeA", 
  "K14205" = "mprF", "K04065" = "OsmY", "K04064" = "OsmE", "K04063" = "OsmC", 
  "K04062" = "OsmB", "K03648" = "UNG",  "K03649" = "mug",  "K21929" = "udg", 
  "K01247" = "alkA", "K13529" = "ada",  "K03652" = "MPG",  "K03575" = "mutY", 
  "K01246" = "tag",  "K10563" = "mutM", "K05522" = "nei",  "K10773" = "NTH", 
  "K01142" = "xthA", "K01151" = "nfo",  "K05982" = "nfi",  "K07462" = "recJ", 
  "K02335" = "polA", "K01972" = "ligA", "K03723" = "mfd",  "K03701" = "uvrA", 
  "K03702" = "uvrB", "K03703" = "uvrC", "K03657" = "uvrD", "K03555" = "mutS", 
  "K07456" = "mutS2", "K03572" = "mutL", "K03573" = "mutH", "K01141" = "sbcB", 
  "K10857" = "exoX", "K03601" = "xseA", "K03602" = "xseB", "K03111" = "ssb", 
  "K02337" = "dnaE", "K03763" = "porC", "K02338" = "dnaN", "K02339" = "holC", 
  "K02340" = "holA", "K02341" = "holB", "K02342" = "dnaQ", "K02343" = "dnaX", 
  "K02344" = "holD", "K02345" = "holE", "K06223" = "dam",  "K03582" = "recB", 
  "K03583" = "recC", "K03581" = "recD", "K03553" = "reaA", "K03629" = "recF", 
  "K03584" = "recO", "K06187" = "recR", "K03550" = "ruvA", "K03551" = "ruvB", 
  "K01159" = "ruvC", "K03655" = "recG", "K04066" = "priA", "K02686" = "priB", 
  "K04067" = "priC", "K02317" = "dnaT", "K10979" = "Ku",   "K01971" = "ligD", 
  "K04564" = "SOD2", "K04565" = "SOD1", "K03781" = "CAT",  "K03782" = "KatG", 
  "K00855" = "prkB", "K01601" = "rbcL", "K01602" = "rbcS", "K28504" = "amoA", 
  "K10945" = "amoB", "K10946" = "amoC", "K02256" = "coxI", "K02262" = "coxIII", 
  "K02274" = "coxA", "K02276" = "coxC", "K00174" = "korA", "K00175" = "korB", 
  "K00244" = "frdA", "K01648" = "ACLY", "K03518" = "coxS", "K03519" = "coxM", 
  "K03520" = "coxL", "K00016" = "LDH",  "K00400" = "mcrB", "K03385" = "nrfA", 
  "K00362" = "nirB", "K00363" = "nirD", "K00366" = "nirA", "K00376" = "nosZ", 
  "K04561" = "norB", "K00368" = "nirK", "K00370" = "narG", "K00371" = "narH", 
  "K02567" = "napA", "K02568" = "napB", "K00374" = "narI", "K00265" = "gltB", 
  "K00284" = "gltS", "K00360" = "nasB", "K00367" = "narB", "K00372" = "nasA", 
  "K01915" = "glnA", "K02586" = "nifD", "K02588" = "nifH", "K02591" = "nifK", 
  "K00260" = "gudB", "K00261" = "gdhA", "K00262" = "gdhA'", "K00860" = "cysC", 
  "K00955" = "cysNC", "K00956" = "cysN", "K00957" = "cysD", "K00958" = "sat", 
  "K00394" = "aprA", "K11180" = "dsrA", "K00456" = "CDO1", "K01011" = "sseA", 
  "K00380" = "cysJ", "K00381" = "cysI", "K00390" = "cysH", "K00392" = "sir", 
  "K08352" = "psrA", "K00335" = "nuoF", "K05299" = "fdhA", "K02297" = "cyoA", 
  "K00425" = "cydA", "K02111" = "atpA", "K00184" = "dmsB", "K04641" = "bop", 
  "K00437" = "hydB", "K18008" = "hydA", "K17218" = "sqr",   "K01991" = "wza", 
  "K16081" = "algE", "K19295" = "algJ", "K03819" = "wcaB", "K03818" = "wcaF", 
  "K16710" = "wcaK", "K10107" = "kpsE", "K19419" = "epsG", "K19420" = "epsA", 
  "K00692" = "sacB", "K09691" = "wzt",  "K07091" = "lptF", "K11720" = "lptG", 
  "K11719" = "lptC", "K13281" = "uvsE", "K03695" = "clpB", "K04043" = "dnaK", 
  "K03686" = "dnaJ", "K04079" = "htpG", "K03771" = "surA", "K06861" = "lptB", 
  "K03101" = "lspA", "K02849" = "rfaQ", "K10112" = "msmX", "K03586" = "ftsL", 
  "K05515" = "mrdA", "K05837" = "mrdB", "K03588" = "ftsW", "K00841" = "patA", 
  "K06324" = "cotA", "K03283" = "hspA", "K10237" = "sugA", "K10238" = "sugB", 
  "K21575" = "susA", "K01546" = "kdpA", "K01547" = "kdpB", "K01548" = "kdpC", 
  "K03316" = "nhaP", "K03499" = "ktrA", "K03498" = "ktrB", "K11747" = "kefB", 
  "K11745" = "kefC", "K09823" = "perR", "K03671" = "trxA", "K00384" = "trxB", 
  "K15974" = "mprA", "K00185" = "dmsC", "K02035" = "ddpA", "K04250" = "RHO",
  "K08929" = "pufM", "K08225" = "entS", "K02362" = "entD", "K06281" = "hyaB", 
  "K06282" = "hyaA", "K01996" = "livF", "K01997" = "livH", "K01998" = "livM", 
  "K01999" = "livK", "K02033" = "ddpB", "K02034" = "ddpC", "K15231" = "aclB",
  "K14138" = "acsB", "K00537" = "arsC", "K16950" = "asrA", "K00198" = "cooS",
  "K17229" = "FCC",  "K20934" = "hzsA", "K00399" = "mcrA", "K15864" = "nirS",
  "K10944" = "pmoA", "K02689" = "psaA", "K02703" = "psbA", "K00234" = "sdhA",
  "K12527" = "ygfK", "K00026" = "MDH2"
)

# 5. Configuración de Metagenomas y Colores ------------------------------------
metabolismo <- c(
  "gap"                           = "#ffffffff", "Carbon"                        = "#af3e4dff", 
  "Energy_Respiration"            = "#ff331fff", "Nitrogen"                      = "#fbc4abff",
  "Sulfur"                        = "#f7ce5bff", "Methane"                       = "#f4f9e9ff",
  "Environment;Cold_Lipids"       = "#c3df86ff", "Environment;Radiation_Repair"  = "#ade1d4ff", 
  "Environment;Osmosis_Transport" = "#4c9f70ff", "Environment;Cell_wall_Biofilm" = "#5e7ce2ff", 
  "Environment;Oxidative_stress"  = "#a675a1ff", "Atmospheric Quimiotrophy"      = "#450ba5ff", 
  "Scavenging"                    = "#92235aff"
)

mis_colores <- c("#82d7d3ff", "#67bfbdff", "#398987ff", "#286160ff", "#cead59ff", "#9c7d2eff")


# 6. Categorías Metabólicas ----------------------------------------------------
categorias <- list(
  Carbon = c(
    "K00174", "K00175", "K01601", "K01602", "K00244", "K01648", "K00016", 
    "K08929", "K05299", "K00400", "K10945", "K10944", "K10946", "K00437", 
    "K18008", "K00855", "K15231", "K14138", "K00198", "K00399", "K00234", "K00026"
  ),
  
  Energy_Respiration = c(
    "K02689", "K02703", "K03520", "K03519", "K00335", "K00425", "K05299", 
    "K02297", "K02111", "K04641", "K04250", "K02274", "K02276", "K02256", 
    "K02262", "K00184", "K00185", "K06281", "K06282"
  ),
  
  Nitrogen = c(
    "K00261", "K00265", "K00260", "K00262", "K00362", "K00363", "K00366", 
    "K00367", "K00360", "K00370", "K00371", "K00372", "K02567", "K02568", 
    "K00374", "K01915", "K02586", "K02588", "K02591", "K03385", "K00376", 
    "K04561", "K00368", "K00284", "K10945", "K10946", "K00437", "K18008", 
    "K28504", "K20934", "K15864"
  ),
  
  Sulfur = c(
    "K00381", "K00392", "K01011", "K00394", "K11180", "K00456", "K00380", 
    "K00390", "K00860", "K00955", "K00956", "K00957", "K00958", "K08352", 
    "K17218", "K16950", "K17229"
  ),
  
  `Environment;Radiation_Repair` = c(
    "K01142", "K01247", "K01971", "K01972", "K02335", "K02337", "K02338", 
    "K02339", "K02340", "K02341", "K02342", "K02343", "K02344", "K02345", 
    "K03111", "K03551", "K03553", "K03575", "K03581", "K03601", "K03648", 
    "K03655", "K03657", "K03686", "K03695", "K03701", "K03702", "K03703", 
    "K03723", "K04043", "K04066", "K04079", "K05522", "K06187", "K07462", 
    "K10563", "K10773", "K10979", "K21929", "K01246", "K01151", "K05982", 
    "K03582", "K03583", "K03550", "K02317", "K13281", "K03649", "K13529", 
    "K03652", "K07456", "K03573", "K01141", "K10857", "K03602", "K03555", 
    "K03572", "K03629", "K03771", "K06223", "K03763", "K03584", "K01159"
  ),
  
  `Environment;Oxidative_stress` = c(
    "K00384", "K03671", "K03781", "K03782", "K04564", "K04565", "K09823", "K15974"
  ),
  
  `Environment;Osmosis_Transport` = c(
    "K01546", "K01547", "K01548", "K03499", "K03498", "K11747", "K11745", 
    "K03316", "K10237", "K10238", "K21575", "K04065", "K04064", "K04063", 
    "K04062", "K19777", "K14205"
  ),
  
  `Environment;Cold_Lipids` = c(
    "K00059", "K00259", "K00507", "K03704", "K08305", "K00232", "K01782", 
    "K01825", "K03921", "K07513", "K10258"
  ),
  
  `Environment;Cell_wall_Biofilm` = c(
    "K01991", "K03588", "K05515", "K05837", "K06861", "K09691", "K10112", 
    "K16081", "K19295", "K03819", "K03818", "K16710", "K10107", "K19419", 
    "K19420", "K07091", "K11720", "K11719", "K03101", "K02849", "K03586", 
    "K06324", "K00841", "K03283", "K00692"
  ),
  
  Scavenging = c(
    "K01996", "K01997", "K01998", "K01999", "K02033", "K02034", "K02035", 
    "K02686", "K04067", "K08225", "K02362"
  ),
  
  `Atmospheric Quimiotrophy` = c(
    "K03518", "K03519", "K03520", "K06281", "K06282", "K00184", "K00185", 
    "K00437", "K18008"
  )
)

# 7. Taxones de Interés ---------------------------------------------------------
taxones_interes <- c(
  "Acidobacteriota", "Alphaproteobacteria", "Actinomycetota", 
  "Ascomycota;Lecanoromycetes", "Bacteria", "Chloroflexota", 
  "Bacteroidota", "Vulcanimicrobiota"
)

# ==============================================================================
# BLOQUE 2: PROCESAMIENTO DE DATOS Y GENERACIÓN DE MATRICES FINALES
# ==============================================================================

# 1. Detección automática de archivos ------------------------------------------
# El script busca cualquier archivo que siga el patrón de salida de su pipeline
tax_files  <- list.files(pattern = "\\.tax\\.wranks$")
kegg_files <- list.files(pattern = "\\.kegg$")

# Función robusta para extraer el ID de la muestra (todo lo anterior al primer punto)
get_sample <- function(x) str_extract(x, "^[^.]+")

tax_samples  <- tibble(file_tax = tax_files, sample = get_sample(tax_files))
kegg_samples <- tibble(file_kegg = kegg_files, sample = get_sample(kegg_files))

# Emparejamiento automático
pairs <- inner_join(tax_samples, kegg_samples, by = "sample")

# VALIDACIÓN 1: Comprobar si hay archivos
if (nrow(pairs) == 0) {
  stop("¡ERROR! No se han encontrado parejas de archivos .tax y .kegg en el directorio actual.")
} else {
  message(glue("Se han detectado {nrow(pairs)} muestras para procesar: {paste(pairs$sample, collapse = ', ')}"))
}

# 2. Configuración de Divisores (Optimizado para Consola) ------------------

muestras_detectadas <- unique(pairs$sample)
divisores <- numeric()

message("\n**********************************************************")
message(">>> CONFIGURACIÓN DE NORMALIZACIÓN")
message("Por favor, introduzca el TOTAL de ORFs para cada muestra.")
message("**********************************************************\n")

for(m in muestras_detectadas) {
  # Forzar la salida del mensaje antes de la lectura
  cat(paste0("--> Total ORFs para [", m, "]: "))
  
  # Usar un bucle de validación para evitar errores de escritura
  repeat {
    entrada <- readline()
    total_orfs <- as.numeric(entrada)
    
    if (!is.na(total_orfs)) {
      divisores[m] <- total_orfs / 10^5
      break
    } else {
      cat("      [!] Error: Entrada no válida. Por favor, introduzca SOLO NÚMEROS: ")
    }
  }
}

message("\n✓ Todos los divisores calculados correctamente.\n")

# 2. Función de procesamiento y Loop (pmap) ------------------------------------
procesar_metagenoma <- function(file_tax, file_kegg) {
  tabla1 <- read.csv(file_tax, header = FALSE, sep = "\t", col.names = c("indice", "taxonomia"))
  tabla2 <- read.csv(file_kegg, skip = 2, sep = "\t", col.names = c("indice", "besthit", "bestave"))
  
  inner_join(tabla2, tabla1, by = "indice") %>%
    group_by(besthit, taxonomia) %>%
    summarise(frecuencia = n(), .groups = "drop")
}

lista_resumenes <- pmap(list(pairs$file_tax, pairs$file_kegg), procesar_metagenoma)
metagenoma_ids <- sprintf("metagenoma%02d", seq_along(lista_resumenes))

# Etiquetado y exportación de parciales CORREGIDO
for (i in seq_along(lista_resumenes)) {
  # Usamos el nombre real de la muestra que ya tienes en 'pairs'
  nombre_real <- pairs$sample[i] 
  
  lista_resumenes[[i]] <- lista_resumenes[[i]] %>% 
    mutate(metagenoma = nombre_real) # <--- AQUÍ: Usar nombre real, no 'metagenoma01'
  
  write.csv(lista_resumenes[[i]], paste0("resumen_", nombre_real, ".csv"), row.names = FALSE)
}

resumen_bipolar_kegg <- bind_rows(lista_resumenes)

# 3. Normalización por Tamaño de Librería (10^5 ORFs) ---------------------------

resumen_bipolar_kegg <- resumen_bipolar_kegg %>%
  mutate(metagenoma = as.character(metagenoma),
         divisor    = divisores[metagenoma],
         frecuencia_normalizada = frecuencia / divisor)

# 4. Simplificación Taxonómica Recursiva ---------------------------------------
transition <- resumen_bipolar_kegg %>%
  mutate(taxonomia = if_else(taxonomia == "" | is.na(taxonomia), "Unclassified", taxonomia),
         taxonomia_simplificada = taxonomia)

for (pattern in names(taxons)) {
  replacement <- taxons[pattern]
  to_replace <- grepl(pattern, transition$taxonomia) & 
    transition$taxonomia_simplificada == transition$taxonomia
  transition$taxonomia_simplificada[to_replace] <- replacement
}

# 5. Definición de Matrices de Salida (df_taxonomia, df_genes) -----------------
df_taxonomia <- transition %>%
  group_by(taxonomia_simplificada, metagenoma) %>%
  summarise(nFreq = sum(frecuencia_normalizada), .groups = "drop")

df_genes <- transition %>%
  group_by(taxonomia_simplificada, metagenoma, besthit) %>%
  summarise(nFreq = sum(frecuencia_normalizada), .groups = "drop")

write.csv(df_genes, "matriz_datos_taxon_bipolar_kegg.csv", row.names = FALSE)

# 6. Integración Funcional y Normalización por nº de genes ---------------------
diccionario <- stack(categorias) %>% rename(besthit = values, categoria = ind)
tam_categorias <- diccionario %>% group_by(categoria) %>% summarise(n_genes = n(), .groups = "drop")

resumen_final <- df_genes %>%
  inner_join(diccionario, by = "besthit", relationship = "many-to-many") %>%
  group_by(metagenoma, categoria, taxonomia_simplificada, besthit) %>%
  summarise(total_nFreq = sum(nFreq), .groups = "drop") %>%
  left_join(tam_categorias, by = "categoria") %>%
  mutate(norm_nFreq = total_nFreq / n_genes)

categorias_unicas <- unique(resumen_final$categoria)

# 7. Objetos de Soporte para Visualización (df_relativa y df_panel) ------------

# Abundancia relativa porcentual
df_relativa <- df_taxonomia %>%
  group_by(metagenoma) %>%
  mutate(porcentaje = (nFreq / sum(nFreq)) * 100) %>%
  ungroup()

# Panel denso para faceteado (asegura n=6 barras por panel con ceros)
df_panel <- resumen_final %>%
  filter(taxonomia_simplificada %in% taxones_interes) %>%
  complete(categoria, taxonomia_simplificada, metagenoma, fill = list(norm_nFreq = 0))

# Actualizar el factor del metagenoma para asegurar el orden cronológico/evento
muestras_reales <- unique(pairs$sample)
col_metagenoma <- mis_colores[1:length(muestras_reales)]
names(col_metagenoma) <- muestras_reales

df_panel$metagenoma <- factor(df_panel$metagenoma, levels = names(col_metagenoma))

# ==============================================================================
# BLOQUE 3: PRODUCCIÓN DE OUTPUTS GRÁFICOS (RENDERIZADO)
# ==============================================================================

# 1. Gestión de Directorios ----------------------------------------------------
carpetas <- c("Taxonomias", "abundancia_genes_kegg", "abundancia_genes_abreviados", 
              "Distribucion_metabolismos", "Categorias_metabolicas", 
              "Categorias_con_taxonomias", "Categorias_con_aportacion_genes")
invisible(lapply(carpetas, function(x) if(!dir.exists(x)) dir.create(x, recursive = TRUE)))

# 2. Plots Taxonómicos (Uso de df_taxonomia y df_relativa) ---------------------

# Composición Absoluta
gg_taxo <- ggplot(df_taxonomia, aes(x = metagenoma, y = nFreq, fill = taxonomia_simplificada)) +
  geom_bar(stat = "identity") + 
  scale_fill_manual(values = phylums) +
  labs(title = "Abundancia de taxones por metagenoma", x = "Evento", y = "ORFs per 10^5", fill = "Taxón") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path("Taxonomias", "taxobar_ambipolar.svg"), plot = gg_taxo, limitsize = FALSE)

# Extracción de Leyenda y Gráfico Limpio
legend <- get_legend(gg_taxo)
ggsave(file.path("Taxonomias", "grafico_sin_leyenda.svg"), gg_taxo + theme(legend.position = "none"), width = 8, height = 6)
ggsave(file.path("Taxonomias", "leyenda.svg"), plot_grid(legend), width = 8, height = 6)

# Composición Relativa (Ya calculada en Bloque 2)
gg_relativo <- ggplot(df_relativa, aes(x = metagenoma, y = porcentaje, fill = taxonomia_simplificada)) +
  geom_bar(stat = "identity", position = "stack") + 
  scale_fill_manual(values = phylums) +
  scale_y_continuous(expand = c(0,0), limits = c(0, 100.1)) +
  labs(title = "Composición Taxonómica Relativa (%)", x = "Metagenoma", y = "Abundancia Relativa (%)") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path("Taxonomias", "taxobar_relativo.svg"), plot = gg_relativo, width = 10, height = 7)

# 3. Iteración por Genes (Uso de df_genes) -------------------------------------

for (i in seq_along(keggs)) {
  kegg_id <- keggs[i]
  abbrev  <- abbrevs[kegg_id]
  df_filt <- df_genes %>% filter(besthit == kegg_id)
  
  if(nrow(df_filt) > 0) {
    p_base <- ggplot(df_filt, aes(x = metagenoma, y = nFreq, fill = taxonomia_simplificada)) +
      geom_bar(stat = "identity", position = "stack") +
      scale_fill_manual(values = phylums) +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path("abundancia_genes_kegg", glue("{kegg_id}_ambipolar.pdf")), 
           plot = p_base + labs(title = kegg_id, y = "Abundancia (norm)"), limitsize = FALSE)
    
    ggsave(file.path("abundancia_genes_abreviados", glue("{abbrev}_ambipolar.pdf")), 
           plot = p_base + labs(title = abbrev, y = "Abundancia (norm)"), limitsize = FALSE)
  }
}

# 4. Distribución Funcional (Uso de resumen_final) -----------------------------

gg_metab <- ggplot(resumen_final, aes(x = metagenoma, y = norm_nFreq, fill = categoria)) +
  geom_bar(stat = "identity") + 
  scale_fill_manual(values = metabolismo) +
  labs(title = "Normalized frequency of ORFs by functional categories", 
       x = "Metagenome", y = expression("ORFs per 10"^5)) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path("Distribucion_metabolismos", "metabolisms_distribution.pdf"), plot = gg_metab)

# Composite Faceteado
gg_comp <- gg_metab + facet_wrap(~ categoria, scales = "free_y") +
  labs(title = "Frecuencia normalizada por categorías metabólicas")
ggsave(file.path("Categorias_metabolicas", "categories_composite.pdf"), plot = gg_comp, width = 14, height = 10)

# 5. Especialización Funcional (Uso de categorias_unicas) ----------------------

for(cat in categorias_unicas) {
  df_cat <- resumen_final %>% filter(categoria == cat)
  cat_clean <- gsub("[^A-Za-z0-9]", "_", cat)
  
  # A. Por Taxonomía
  p_tax <- ggplot(df_cat, aes(x = metagenoma, y = norm_nFreq, fill = taxonomia_simplificada)) +
    geom_bar(stat = "identity") + scale_fill_manual(values = phylums) +
    labs(title = paste("Taxonomía en -", cat), y = "Norm Freq / n genes") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
  ggsave(file.path("Categorias_con_taxonomias", paste0("taxfun_", cat_clean, ".pdf")), plot = p_tax)
  
  # B. Por Aportación de Genes (Abreviados)
  df_cat <- df_cat %>% mutate(besthit_abbrev = ifelse(is.na(abbrevs[besthit]), besthit, abbrevs[besthit]))
  p_gen <- ggplot(df_cat, aes(x = metagenoma, y = norm_nFreq, fill = besthit_abbrev)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = paleta_manual) +
    labs(title = paste("Genes en -", cat), y = "Norm Freq / n genes", fill = "Gen") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path("Categorias_con_aportacion_genes", paste0("gencateg_", cat_clean, ".pdf")), plot = p_gen)
}

# 6. Gran Panel (Uso de df_panel preparado en Bloque 2) -------------------------

gg_facet <- ggplot(df_panel, aes(x = metagenoma, y = norm_nFreq, fill = metagenoma)) +
  geom_col(position = "dodge") +
  facet_grid(rows = vars(taxonomia_simplificada), cols = vars(categoria), scales = "free_y") +
  scale_fill_manual(values = col_metagenoma) +
  labs(title = "Contribución de taxones a categorías metabólicas", y = expression("ORFs por 10"^5)) +
  theme_minimal() + theme(axis.text.x = element_blank(), strip.text = element_text(size = 8, face = "bold"))

ggsave("facet_taxon_categoria_metagenoma.pdf", plot = gg_facet, width = 20, height = 14, limitsize = FALSE)


##SELECCION ESTADÍSTICA DE GRUPOS RELEVANTES POR CONTRIBUCION DE NÚMERO DE GENES DEDICADOS A UNA CATEGORÍA##
############################################################################################################

# 1. Agrupar por Categoría y Taxón, sumando la contribución total
top_contribuyentes <- resumen_final %>%
  group_by(categoria, taxonomia_simplificada) %>%
  summarise(contribucion_total = sum(total_nFreq), .groups = "drop") %>%
  # 2. Ranking dentro de cada categoría
  group_by(categoria) %>%
  slice_max(order_by = contribucion_total, n = 10) %>%
  mutate(ranking = row_number()) %>%
  ungroup()

# 3. Visualización rápida del Top 10 para inspección
# Esto le permitirá ver si sus 8 taxones de interés coinciden con el Top real
print(top_contribuyentes)

# 4. Exportar para revisión en Excel
write.csv(top_contribuyentes, "Top10_Contribuyentes_por_Categoria.csv", row.names = FALSE)

# 5. Opcional: ¿Quiénes son los "otros"? 
# Calcular cuánto porcentaje de la función cubren estos 10 principales
cobertura_funcional <- resumen_final %>%
  group_by(categoria) %>%
  summarise(total_categoria = sum(total_nFreq)) %>%
  left_join(
    top_contribuyentes %>% group_by(categoria) %>% summarise(suma_top10 = sum(contribucion_total)),
    by = "categoria"
  ) %>%
  mutate(porcentaje_cobertura = (suma_top10 / total_categoria) * 100)

print(cobertura_funcional)



# 1. Identificar el Top 10 de taxones por categoría (basado en nFreq acumulado)
top_taxones_por_cat <- resumen_final %>%
  group_by(categoria, taxonomia_simplificada) %>%
  summarise(total_nFreq_tax = sum(total_nFreq), .groups = "drop") %>%
  group_by(categoria) %>%
  slice_max(order_by = total_nFreq_tax, n = 10) %>%
  pull(taxonomia_simplificada) %>%
  unique() # Obtenemos una lista única de todos los "líderes" funcionales

# 2. Redefinir df_panel usando este filtro dinámico
df_panel <- resumen_final %>%
  filter(taxonomia_simplificada %in% top_taxones_por_cat) %>%
  # Aseguramos que todas las combinaciones existan (rellenando con 0)
  complete(categoria, taxonomia_simplificada, metagenoma, fill = list(norm_nFreq = 0))

# 3. Asegurar el orden de los metagenomas según su paleta de colores
df_panel$metagenoma <- factor(df_panel$metagenoma, levels = names(col_metagenoma))

# Crear gráfico faceteado con el nuevo df_panel
gg_facet_top <- ggplot(df_panel, aes(x = metagenoma, y = norm_nFreq, fill = metagenoma)) +
  geom_col(position = "dodge", show.legend = TRUE) +
  facet_grid(
    rows = vars(taxonomia_simplificada), 
    cols = vars(categoria), 
    scales = "free_y"
  ) +
  scale_fill_manual(values = col_metagenoma) +
  labs(
    title = "Contribución de los principales taxones por categoría metabólica",
    subtitle = "Top 10 contribuyentes identificados empíricamente",
    x = NULL, # Quitamos etiquetas del eje X para evitar saturación
    y = expression("ORFs per 10"^5)
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(), # Las barras se identifican por el color/leyenda
    axis.ticks.x = element_blank(),
    strip.text.x = element_text(size = 9, face = "bold", angle = 0),
    strip.text.y = element_text(size = 7, face = "italic"), # Nombres científicos en cursiva
    panel.spacing = unit(0.5, "lines"),
    legend.position = "bottom"
  )

# Guardar con dimensiones extendidas para acomodar el Top 10
ggsave(
  filename = "facet_top_contribuyentes_dinamico.pdf",
  plot = gg_facet_top,
  width = 22,   # Aumentamos ancho por las categorías
  height = 18,  # Aumentamos alto por la cantidad de taxones
  limitsize = FALSE
)

