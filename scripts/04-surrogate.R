## =====================================
## DDUADS Workflow - Surrogate Modeling
## =====================================


require(jsonlite)
library(data.table)
library(tidyverse)
library(lhs)


# Specify output directory for upf
data_directory = "../data/"


## Define the number of runs (instances) per scenario defined below
replicates.per.scenario <- 10

total.scenarios <- 20 # 9 art x 9 art prep scenarios

total.runs <- replicates.per.scenario*total.scenarios

## Define stop tick
## If starting from 0 this will be the duration of the experiment in days (i.e., 10950 = 30 years)
## If starting from a checkpoint, add the desired duration of the experiment plus the duration of the checkpoint
# we are doing a 10 year experiment after a 20 year checkpoint + 
# 2 years stable period after checkpoint before implementing the changes (to visualize before and after changes)
# total duration = 7300 + (12*365)
stop.at <- 11680

upf_check <- stream_in(file("../../../../checkpoints/data/260127_posterior_checkpoint/upf_checkpoint_5d_100_json.txt"))

upf_check_calib_param <- upf_check[, c("transmission.probability.insertive.infected",
                                "prop.casual.sex.acts",
                                "prop.steady.sex.acts",
                                "prep.bl.use.prop.0",
                                "transmission.probability.receptive.infected")]
upf_check_calib_param$prep.bl.use.prop.1 <- upf_check_calib_param$prep.bl.use.prop.0
upf_check_calib_param$restore.file <- paste0("/project/ahotton/afadikar/git/INFORM-HIV-Analysis/version_specific_analysis/v0/checkpoints/experiments/260127_checkpoint_5d_100/instances/instance_", 1:100, "/output/checkpoint.dill")

art.years.to.adjust <- 1
art.adjustment.at <- 8031 # start 2 years after a stable checkpoint so we can see what was happening before the intervention

prep.years.to.adjust <- 1
prep.adjustment.at <- 8031 # 7300 (checkpoint duration) + 365*12 (2 years stable + 10 years experiment) = 8030 -> start at 8031

external.infections.multiplier <- 0.23

upf_check_other_param <- data.frame(stop.at = stop.at, 
                                    external.infections.multiplier = external.infections.multiplier,
                                    art.years.to.adjust = art.years.to.adjust,
                                    art.adjustment.at = art.adjustment.at, 
                                    prep.years.to.adjust = prep.years.to.adjust,
                                    prep.adjustment.at = prep.adjustment.at)

upf_check_fixed <- merge(upf_check_calib_param, upf_check_other_param, by = NULL)

# generate an LHS design for art and prep yearly adjustment

set.seed(260131)
d <- randomLHS(n = total.scenarios, k = 2)

# scale to native art.yearly.adjustment and prep.yearly.adjustment
d_native <- apply(d, 2, function(x) -0.75 + 0.75  * x)
d_native <- cbind(d_native[rep(1:total.scenarios, each = replicates.per.scenario), ], 
                  as.integer(rep(1:replicates.per.scenario, total.scenarios)))

prep.art.yearly.adjustment <- d_native
colnames(prep.art.yearly.adjustment) <- c("prep.yearly.adjustment", "art.yearly.adjustment", "random.seed")


dt <- merge(prep.art.yearly.adjustment, upf_check_fixed, by=NULL)
dt <- as.data.table(dt) 

dt


# Add run number 

dt[, run := 1:nrow(dt)] 