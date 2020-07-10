The code below replicates two of the analyses described in “[Evaluating
Bayesian Radiocarbon-dated Event-Count \[REC\] Models for the study of
long-term human and environmental
processes](https://osf.io/preprints/socarxiv/mvt3b/).” The first
analysis involves reponse data (event-counts based on randomly generated
dates in years BP) that have no chronological error while the second
involves a full multi-level model for the same data with chronological
uncertainty. All other analyses described in the paper just referenced
can be run using the same general process.

First, we need to load required R libraries.

*Libraries*

    library(clam)
    library(nimble)
    library(ggplot2)
    library(ggpubr)

Then, we need to simulate some response data. For this demo, we will use
a simple monotonic (exponential) increasing process. We will pass that
process to R’s `sample()` function as the ‘prob’ argument. The idea is
to use the function to weight the probability that a given date (year
BP) will be randomly drawn from all of the possible dates in a
predetermined range. These dates will then constitute the sample used in
the rest of the analyses.

Some parameters need to be chosen. For consistency, we can use the same
settings here, but other options could be explored, obviously. The first
parameter is the rate of increase for the monotonic function. In the
paper that rate was labelled *β* and set at  ± 0.004—of course, in R the
Greek letter wasn’t used; it’s just *B* in the code below. The next
parameter is the length of the span of time for the response data, which
was set at 1000 years. Then, a start date was chosen at random from
between 40000 and 2000 BP. This range was used to keep the simulated
data well away from the ends of the radiocarbon calibration curve. The
start date used in the paper was 6000 BP, which meant the end was 5001
BP. The last parameter is the number of dates to sample, which was set
at 1000.

*Parameters*

    B <- 0.004
    span = 1000
    Ndates = 1000
    start = 6000
    end = 5001

With the necessary parameters set, we can evaluate the montonic process
and pass it to the `sample()` function in order to generate a random
sample of dates (years BP). These dates are simulated event times, which
we can then count per unit of time (years, in this case) in order to
create count-based time-series for exploring REC models.

*Simulate Calendar Dates*

    prob_fun <- exp(0:(span-1) * B)
    simdates <- sample(x=start:end,size=Ndates,replace=T,prob=prob_fun)
    event_counts <- as.data.frame(table(simdates))
    names(event_counts) <- c("YBP","Count")
    event_counts$YBP <- as.numeric(levels(event_counts$YBP))
    event_counts$Count <- as.numeric(event_counts$Count)

Before going on, we can plot the event-count series and make sure it’s
increasing with time as expected:

![Simulated Event-Count
Data](https://github.com/wccarleton/hirecm/wiki/Replication_files/figure-markdown_github/unnamed-chunk-1-1.png)

Using functions from the `clam` package, the simulated calendar dated
event series needs to be turned into corresponding radiocarbon dates and
then calibrated. We will use `lapply()` to create a list of calibrated
radiocarbon date densities evaluated at an annual resolution.

*Get and Calibrate Radiocarbon Dates*

    simc14 <- t(sapply(simdates,calBP.14C))
    c14post <- lapply(1:Ndates,function(x)calibrate(simc14[x,1],simc14[x,2],graph=F)$calib)

The first of these densities (calibrated radiocarbon dates) looks like
this:

``` r
head(c14post[[1]])
```

    ##      [,1]         [,2]
    ## [1,] 4866 5.207306e-06
    ## [2,] 4867 9.981655e-06
    ## [3,] 4868 1.475600e-05
    ## [4,] 4869 1.953035e-05
    ## [5,] 4870 2.430470e-05
    ## [6,] 4871 9.169947e-05
