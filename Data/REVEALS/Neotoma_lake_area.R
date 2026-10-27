# how to grab lake areas from a Neotoma download?
# there is an 'area' column in output from neotoma2::samples function

# hmm, looks like site$area is NOT what you want, as it does not match known lake areas (e.g. value for Mono Lake is waaay to big to be area in hectares)
# I suspect that is instead the area of the bounding box assigned to the site, which may be far larger than the area of a lake contained within that box

# here's a tutorial for querying neotoma API in R:
# https://hoffmanick.github.io/neotomaTutorials/neo_apis.html

# here's the Neotoma schema:
# https://open.neotomadb.org/dbschema/
# note that lakeparameters has 24350 rows and lakeparametertypes has 21 rows

library(httr)
library(jsonlite)

library(dplyr)
library(reshape2)

# first, some example API calls
  # here's pulling taxon occurrences based on a specific value of a key (taxonid)
    #firstAPI = httr::GET("https://api.neotomadb.org/v2.0/data/occurrences?taxonid=35619&limit=50")
    #print(firstAPI)
    
    #firstAPI_insides = content(firstAPI)$data
    #print(firstAPI_insides[1])
  
  # here's pulling an entire table (taxa), limited only by the 'limit' argument
  # note that you need the entirety of "?count=false&limit=99999&offset=0" to successfully grab the table
    #taxa = content(GET("https://api.neotomadb.org/v2.0/data/dbtables/taxa?count=false&limit=99999&offset=0"))$data
  
# get lakeparameters table
  lakeAPI = httr::GET('https://api.neotomadb.org/v2.0/data/dbtables/lakeparameters?count=false&limit=25000&offset=0')
  print(lakeAPI)
  
  lakeAPI_insides = content(lakeAPI)$data
  
# get lakeparametertypes table
  laketypeAPI = httr::GET('https://api.neotomadb.org/v2.0/data/dbtables/lakeparametertypes?count=false&limit=100&offset=0')
  print(laketypeAPI)
  
  laketypeAPI_insides = content(laketypeAPI)$data
  
# assemble data from lakeparameters and lakeparametertypes into a data.frame
  # first, unpack data into matrices
    lake_mat = matrix(nrow=length(lakeAPI_insides),ncol=5)
    
    for (i in seq(length(lakeAPI_insides))) {
      for (j in seq(5)) {
        if(!is.null(lakeAPI_insides[[i]][[j]])) {
          lake_mat[[i,j]] = lakeAPI_insides[[i]][[j]]
        }
      }
    }
    
    colnames(lake_mat) = c('siteid', 'lakeparameterid', 'value', 'recdatecreated', 'recdatemodified')
    lake_mat = as.data.frame(lake_mat)
    
    laketype_mat = matrix(nrow=length(laketypeAPI_insides),ncol=6)
    
    for (i in seq(length(laketypeAPI_insides))) {
      for (j in seq(6)) {
        if(!is.null(laketypeAPI_insides[[i]][[j]])) {
          laketype_mat[[i,j]] = laketypeAPI_insides[[i]][[j]]
        }
      }
    }
  
    colnames(laketype_mat) = c('lakeparameterid', 'lakeparametercode', 'lakeparametershortname', 'lakeparameter', 'recdatecreated', 'recdatemodified')
    laketype_mat = as.data.frame(laketype_mat)
    
  # now join them both on lakeparameterid, resulting in a long-format data.frame, then cast to wide
    lake_df = left_join(lake_mat, laketype_mat, by = 'lakeparameterid')
    lake_df = reshape2::dcast(lake_df, siteid ~ lakeparameter, value.var = 'value')
  
  # export
    write.csv(lake_df, './Neotoma_full_lakeparameters.csv', row.names = FALSE)
  
# OLD: this pulls wrong info, as "area" grabbed here IS NOT a lake area; I think it's area of bounding box drawn around each site
  # those boxes are not always terribly precise (e.g. box may be intentionally overdrawn due to imperfect location knowledge or prevention of vandalism)
#Neotoma_dir = 'C:/Users/Riley Hayes/Postdoc/Programming/fossilpol/FOSSILPOL-workflow/fossilpol_03-20-2026_fullNA/Data/Input/Neotoma_download/'

#Neotoma_DL = readRDS(paste0(Neotoma_dir,
                   #       list.files(paste0(Neotoma_dir),
                   #                  pattern = '.rds')))
#library(data.table)

#moo = lapply(Neotoma_DL, function(bv){ has_area = bv$site$area;
           #                            if(is.null(has_area) == TRUE){ has_area = NA };
             #                          vnb = data.frame(site_id = bv$site$siteid,
            #                                            site_name = bv$site$sitename,
                        #                                dep_env = bv$site$collectionunit$depositionalenvironment,
                         #                               site_area = has_area);
                         #             return(vnb)} )

#area_df = rbindlist(moo)

#write.csv(area_df, './Neotoma_site_area.csv')


#firstAPI = GET("https://api.neotomadb.org/v2.0/data/occurrences?taxonid=35619&limit=10")

#print(firstAPI)