# harmonize data from Neotoma download according to Whitemore et al. (2025) Table 1
# this script is largely a copy of the one in Harmonisation folder of Fossilpol directories
library(stringr)
#library(stringdist)
# note: need to modify this so it also spits out ecogroup

# read data
Neo_dl = read.csv('./Data/Harmonization/Neotoma_DL_taxa - initial with ecogroups.csv')
Whitmore_tbl = read.csv('./Data/Harmonization/Whitmore et al 2005 - taxon csv.csv')

# get family/genus names from Neotoma names
  Neo_dl$split = str_split_i(Neo_dl$x, ' ', 1)
  Neo_dl$split = tolower(Neo_dl$split)

# EXACT match neotoma family/genus names on my condensed Whitmore names
  Neo_dl$Whitmore = Whitmore_tbl$condensed[match(Neo_dl$split, Whitmore_tbl$condensed)]
  
# now let's try and catch anything that slipped through 
  # ACTUALLY, no, better to do that manually
  
# go to Whitmore names, and split off characters in families preceeding 'aceae'
  #Whitmore_fam_ids = grep('aceae', Whitmore_tbl$condensed)
 # Whitmore_fams_full = Whitmore_tbl$condensed[Whitmore_fam_ids]
  #Whitmore_fams_clip = unique(str_split_i(Whitmore_tbl$condensed[Whitmore_fam_ids], 'aceae', 1))
  
# go back to any Neotoma strings that failed to exact match, and try approximate matching the family strings
  #no_match = is.na(Neo_dl$Whitmore)
  
  # not sure if method + maxDist here give satisfactory results
  # actually this is kinda poor; maybe just do these manually
  #Neo_dl$Whitmor[no_match] = Whitmor_fams_full[amatch(Neo_dl$split[no_match], Whitmor_fams_clip, method = 'osa', maxDist = 5)]

# replace any remaining NAs with delete
# actually, I think I prefer keeping these as NA. It's easier to manually check these if they contain a value that isn't acceptable as final   
  #Neo_dl$Whitmore = replace(Neo_dl$Whitmore, is.na(Neo_dl$Whitmore), 'delete')
  
# export harmonization table TO MANUALLY CHECK
  # things ESPECIALLY to look out for are genera that couldn't be matched to Whitmore's family-level designation
  # e.g. rhamnus ought to be rhamnaceae_vitiaceae, but that can't be auto-matched
  # ditto for all those combined two-genus/family designations (e.g. ostrya_carpinus)

# before export, sort df by split column
  Neo_dl = Neo_dl[order(Neo_dl$split),]
  
write.csv(Neo_dl, './Data/Harmonization/Neotoma_WhitmoreHarmonize.csv')


