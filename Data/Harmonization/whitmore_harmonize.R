# harmonize data from Neotoma download according to Whitemore et al. (2025) Table 1
# this script is largely a copy of the one in Harmonisation folder of Fossilpol directories
library(stringr)

# read data
Neo_dl = read.csv('./Data/Harmonization/Neotoma_DL_taxa - initial with ecogroups.csv')
Whitmore_tbl = read.csv('./Data/Harmonization/Whitmore et al 2005 - taxon csv.csv')

# get family/genus names from Neotoma names
  Neo_dl$split = str_split_i(Neo_dl$x, ' ', 1)
  Neo_dl$split = tolower(Neo_dl$split)

# EXACT match neotoma family/genus names on my condensed Whitmore names
  Neo_dl$Whitmore = Whitmore_tbl$condensed[match(Neo_dl$split, Whitmore_tbl$condensed)]
  
# export harmonization table TO MANUALLY CHECK
  # things ESPECIALLY to look out for are genera that couldn't be matched to Whitmore's family-level designation
  # e.g. rhamnus ought to be rhamnaceae_vitiaceae, but that can't be auto-matched
  # ditto for all those combined two-genus/family designations (e.g. ostrya_carpinus)

# before export, sort df by split column
  Neo_dl = Neo_dl[order(Neo_dl$split),]
  
write.csv(Neo_dl, './Data/Harmonization/Neotoma_WhitmoreHarmonize.csv')


