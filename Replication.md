The code below replicates two of the analyses described in "[Evaluating Bayesian Radiocarbon-dated Event-Count \[REC\] Models for the study of long-term human and environmental processes](https://osf.io/preprints/socarxiv/mvt3b/)." The first analysis involves reponse data (event-counts based on randomly generated dates in years BP) that have no chronological error while the second involves a full multi-level model for the same data with chronological uncertainty. All other analyses described in the paper just referenced can be run using the same general process.

1: No Chronological Error
=========================

In this section, we run a simple Bayesian Negative-Binomial model that does not account for chronological uncertainty. The objective is to ensure the model proposed in the paper can be used to correctly estimate a target parameter when there is no chronological uncertainty in the response data.

R Requirements
--------------

First, we need to load required R libraries.

*Libraries*

``` r
library(nimble)
library(ggplot2)
library(ggpubr)
```

Simulate Data
-------------

Then, we need to simulate some response data. For this demo, we will use a simple monotonic (exponential) increasing process. We will pass that process to R's `sample()` function as the 'prob' argument. The idea is to use the function to weight the probability that a given date (year BP) will be randomly drawn from all of the possible dates in a predetermined range. These dates will then constitute the sample used in the rest of the analyses.

Some parameters need to be chosen. For consistency, we can use the same settings here, but other options could be explored, obviously. The first parameter is the rate of increase for the monotonic function. In the paper that rate was labelled *β* and set at ±0.004---of course, in R the Greek letter wasn't used; it's just *B* in the code below. The next parameter is the length of the span of time for the response data, which was set at 1000 years. Then, a start date was chosen at random from between 40000 and 2000 BP. This range was used to keep the simulated data well away from the ends of the radiocarbon calibration curve. The start date used in the paper was 6000 BP, which meant the end was 5001 BP. The last parameter is the number of dates to sample, which was set at 1000.

*Parameters*

``` r
B <- 0.004
span = 1000
Ndates = 1000
start = 6000
end = 5001
```

With the necessary parameters set, we can evaluate the montonic process and pass it to the `sample()` function in order to generate a random sample of dates (years BP). These dates are simulated event times, which we can then count per unit of time (years, in this case) in order to create count-based time-series for exploring REC models.

*Simulate Calendar Dates*

``` r
prob_fun <- exp(0:(span-1) * B)
simdates <- sample(x=start:end,size=Ndates,replace=T,prob=prob_fun)
event_counts <- as.data.frame(table(simdates))
names(event_counts) <- c("YBP","Count")
event_counts$YBP <- as.numeric(levels(event_counts$YBP))
event_counts$Count <- as.numeric(event_counts$Count)
```

Before going on, we can plot the event-count series and make sure it's increasing with time as expected:

![Simulated Event-Count Data](https://github.com/wccarleton/hirecm/wiki/Replication_files/figure-markdown_github/EventCountPlot-1.png)

Nimble Model
------------

As desceribed in the paper, the proposed model is based on a Negative-Binomial regression. That core model has the following form:

$\\begin{align\*}  y\_n & \\sim NB(e^{r},p\_n), \\\\  r & = \\beta\_0 + \\beta x\_n. \\end{align\*}$

![Short Model](https://github.com/wccarleton/hirecm/wiki/Assets/latext_math_rec.svg)

The parameter *r* in the second equation is the regression function and we are trying to estimate *β*, which we set above to ±0.004. To estimate the model's parameters, we will use the R package `Nimble`---a package for writing Bayesian models and estimating their parameters with MCMC. I suggest you read through the documentation on that project's website since this document is not intended to be a tutorial.

First, we need to set up the `Nimble` model.

``` r
nbCode <- nimbleCode({
   B0 ~ dnorm(mean=0,sd=100)
   B ~ dnorm(mean=0,sd=100)
   for (n in 1:N) {
      lambda[n] <- exp(B0 + X[n] * B)
      p[n] ~ dunif(1e-10,1-1e-10)
      Y[n] ~ dnegbin(size=lambda[n],prob=p[n])
      y[n] ~ dnegbin(size=lambda[n],prob=p[n])
   }
})
```

Nimble is an excellent tool, but it takes some getting used to because it requires inputs that can be very un-R-like. The code block above is used to establish `nodes` in a directed acyclic graph structure that will be used in an MCMC simulation. The declarations each create a node and the ∼ symbol indicates stochastic nodes while the `<-` function indicates a deterministic node. Any variable, like `X` or `N`, that hasn't been declared will have to be passed into the `Nimble` functions before the MCMC is run.

The loop in the code block is repeatedly assinging distributions---like the uniform (`dunif`) and Negative-Binomial (`dnegbin`)---to nodes in the graph. As you can see, the model (graph) will have one `B0` node, one `B` node, n `lambda` nodes, n `p` nodes, and so on. At this point, nothing has happened other than defining nodes and establishing the structure of the graph. The `Y` nodes will contain data (event counts), while all other stochastic nodes will be repeatedly resampled during the MCMC. The only deterministic node will also have its value changed throughout the simulation, of course, as the values for `B0` and `B` are randomly sampled. The `y` nodes were included because we want to look at the posterior predictive distribution---these allow us to estimate Bayesian credible intervals for the regression function.

Now we can set some variables that `Nimble` will use:

``` r
Y <- rev(event_counts$Count)
X <- 0:(span - 1)
N <- length(Y)
```

The `Y` vector needed to be reversed because the calendar dates are all in years BP, which means they would be ordered in reverse-time by R going from the smallest value (most recent date) to the largest value (oldest date). We want them to line up with the passage of time (`X`) going in the correct direction. We can also reduce the impact of rounding/precision errors caused by using the log-link function (having the regression function in the exponent of *e*) by shifting the start date from 6000 BP to 0---the rate parameter (*β*) in question is a rate in time, meaning that the calendar value (e.g., 6000 BP) isn't relevant; a year is a year regardless of when in the calendar it occurs.

The rest of this code is setting parameters to be passed to `Nimble` in order to build the model given the specification above and setup the MCMC.

This block creates a nimble model object:

``` r
nbData <- list(Y=Y,
                X=X)

nbConsts <- list(N=N)

nbInits <- list(B=0,
                B0=0)

nbModel <- nimbleModel(code=nbCode,
                        data=nbData,
                        inits=nbInits,
                        constants=nbConsts)
```

    ## defining model...

    ## building model...

    ## setting data and initial values...

    ## running calculate on model (any error reports that follow may simply reflect missing values in model variables) ... 
    ## checking model sizes and dimensions... This model is not fully initialized. This is not an error. To see which variables are not initialized, use model$initializeInfo(). For more information on model initialization, see help(modelInitialization).
    ## model building finished.

This line then compiles the `Nimble` model (remember it's essentially a graph) to C++ code. Doing this massively accelerates the runtime.

``` r
C_nbModel <- compileNimble(nbModel, showCompilerOutput = FALSE)
```

    ## compiling... this may take a minute. Use 'showCompilerOutput = TRUE' to see C++ compilation details.

    ## compilation finished.

Next, we configure the MCMC provided by `Nimble`:

``` r
nbModel_conf <- configureMCMC(nbModel)
```

    ## ===== Monitors =====
    ## thin = 1: B0, B, p
    ## ===== Samplers =====
    ## RW sampler (501)
    ##   - B0
    ##   - B
    ##   - p[]  (499 elements)
    ## posterior_predictive sampler (499)
    ##   - y[]  (499 elements)

In particular, we want to add a set of MCMC monitors for the `y` variable, which will allow us to estimate predictive error (posterior credible intervals) for the regression model. Other variables in the model specificaiton are monitored by default, but which variables are monitored and output after the model has run can be changed (see the [Nimble](https://r-nimble.org/documentation-2) documentation).

``` r
nbModel_conf$addMonitors2(c("y"))
```

    ## thin = 1: B0, B, p
    ## thin2 = 1: y

We also want to change the samplers in the MCMC. It has been found that using a more advanced sampler is better for models that have parameters that are correlated. This is generally going to be the case in many regression models because the terms in the regression can potentially trade off to get similar results (a bigger intercept can compensate for a smaller covariate regression coefficient). Correlated parameters can lead to really inefficient sampling and for some models this can mean the MCMC never seems to converge on stable posterior estimates. So, it's a good idea to group paramters that are likely to be correlated. `Nimble` would do this automatically with some parameters (like regression coefficients including an intercept term) if they have been declared in a certain way. In this code, however, we declared regression parameters above individually and have to group them manually. The `Nimble` team have found that an adaptive factor slice sampler can drastically improve sampling for correlated parameters, so we will use it here. (Note that the samplers for relevant parameters have to be removed first because `Nimble` automatically sets up samplers when the MCMC is configured)

``` r
nbModel_conf$removeSamplers(c("B","B0"))
nbModel_conf$addSampler(target=c("B","B0"),type="AF_slice")
```

Now we build the MCMC and compile it to C++ code as well:

``` r
nbModelMCMC <- buildMCMC(nbModel_conf,thin=1,enableWAIC = TRUE)
```

    ## Monitored nodes are valid for WAIC

``` r
C_nbModelMCMC <- compileNimble(nbModelMCMC,project=nbModel)
```

    ## compiling... this may take a minute. Use 'showCompilerOutput = TRUE' to see C++ compilation details.

    ## compilation finished.

Then, we set the number of iterations and the random seed (to make the output reproducible):

``` r
niter=200000
set.seed(1)
```

Lastly, we run the MCMC and store the MCMC chains (monitored variables) as a matrix in the variable `samples`:

    samples <- runMCMC(C_nbModelMCMC, niter=niter)

After a long wait for the simulation to finish, the variable `samples` will be a list. The list contains two elemenets, each of which are a matrix with MCMC chains in them. The columns of the matrix contain the monitored model variables and the rows contain values of the simulation for each iteration. Given the specification set out above, the first list element of `samples` (`samples$samples`) contains the matrix of MCMC chains for the variables `B0`, `B`, and `p`, while the second element (`samples$samples2`) contains the matrix of MCMC chains for the variable `y`.

``` r
head(samples$samples[,c(1,2)])
```

    ##                  B          B0
    ## [1,]  7.432428e-06 -0.04020545
    ## [2,] -6.815916e-05 -0.35022527
    ## [3,]  2.852536e-04 -0.75309012
    ## [4,]  3.512048e-04 -0.70479036
    ## [5,]  5.139019e-04 -0.68149083
    ## [6,]  7.353582e-04 -0.80413012

``` r
head(samples$samples2[,c(1,2)])
```

    ##      y[1] y[2]
    ## [1,]    0    2
    ## [2,]    0    0
    ## [3,]    0    0
    ## [4,]    1    1
    ## [5,]    0    2
    ## [6,]    0    4

2: Radiocarbon-dated Event-Count Model
======================================

In this section, we introduce chronological uncertainty by turning the calendar dated count series simulated in the previous section into a set of radiocarbon dates and calibrate those dates as would be done in practice.

R Requirements
--------------

Again, we need to load required R libraries.

*Libraries*

``` r
library(clam)
library(nimble)
library(ggplot2)
library(ggpubr)
```

Using functions from the `clam` package, the simulated calendar dated event series needs to be turned into corresponding radiocarbon dates and then calibrated. We will use `lapply()` to create a list of calibrated radiocarbon date densities evaluated at an annual resolution.

*Get and Calibrate Radiocarbon Dates*

    simc14 <- t(sapply(simdates,calBP.14C))
    c14post <- lapply(1:Ndates,function(x)calibrate(simc14[x,1],simc14[x,2],graph=F)$calib)

The first of these densities (calibrated radiocarbon dates) looks like this:

``` r
head(c14post[[1]])
```

    ##      [,1]         [,2]
    ## [1,] 5037 1.234760e-06
    ## [2,] 5038 1.704644e-06
    ## [3,] 5039 2.174529e-06
    ## [4,] 5040 2.644413e-06
    ## [5,] 5041 1.468563e-05
    ## [6,] 5042 2.672684e-05

The first column in the data-frame head above is the year BP and the second is the density of the relevant calibrated radiocarbon date. There are going to be 1000 of these 2-column matrices in the `c14post` list corresponding to the 1000 dates we randomly generated.
