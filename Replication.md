The code below replicates two of the analyses described in "[Evaluating Bayesian Radiocarbon-dated Event-Count \[REC\] Models for the study of long-term human and environmental processes](https://osf.io/preprints/socarxiv/mvt3b/)." The first analysis involves reponse data (event-counts based on randomly generated dates in years BP) that have no chronological error while the second involves a full multi-level model for the same data with chronological uncertainty. All other analyses described in the paper just referenced can be run using the same general process.

First, we need to load required R libraries.

    library(clam)
    library(nimble)
    library(ggplot2)
    library(ggpubr)

Then, we need to simulate some response data. For this demo, we will use a simple monotonic (exponential) increasing process. We will pass that process to R's sample() function as the 'prob' argument. The idea is to use the function to weight the probability that a given date (year BP) will be randomly drawn from all of the possible dates in a predetermined range. These dates will then constitute the sample used in the rest of the analyses.

Some parameters need to be chosen. For consistency, we can use the same settings here, but other options could be explored, obviously. The first parameter is the rate of increase for the monotonic function. In the paper that rate was labelled **B** and set at +/- 0.004. The next parameter is the length of the span of time for the response data, which was set at 1000 years. Then, a random start date was chosen---6000 BP.

    B <- 0.004
    span = 1000
    Ndates = 1000
    start = 6000
    end = 5000

With the necessary parameters set, we can evaluate the montonic process and pass it to the sample() function in order to generate a random sample of dates (years BP). These dates are simulated event times, which we can then count per unit of time (years, in this case) in order to create count-based time-series for exploring REC models.

    prob_fun <- exp(0:(span-1) * B)
    simdates <- sample(x=start:(end + 1),size=Ndates,replace=T,prob=prob_fun)
    event_counts <- as.data.frame(table(simdates))
    names(event_counts) <- c("YBP","Count")
    event_counts$YBP <- as.numeric(levels(event_counts$YBP))
    event_counts$Count <- as.numeric(event_counts$Count)

Before going on, we can plot the event-count series and make sure it's increasing with time as expected.

![Simulated Event-Count Data](https://github.com/wccarleton/hirecm/wiki/Replication_files/figure-markdown_github/unnamed-chunk-1-1.png)

    sim_c14 <- t(sapply(simdates,calBP.14C))
    simc14sample <- sim_c14[sample(1:nrow(sim_c14),size=Ndates),]
    c14post <- lapply(1:Ndates,function(x)calibrate(simc14sample[x,1],simc14sample[x,2],graph=F)$calib)
