The code below replicates two of the analyses described in "[Evaluating Bayesian Radiocarbon-dated Event-Count \[REC\] Models for the study of long-term human and environmental processes](https://osf.io/preprints/socarxiv/mvt3b/)." The first analysis involves reponse data (event-counts based on randomly generated dates in years BP) that have no chronological error while the second involves a full multi-level model for the same data with chronological uncertainty. All other analyses described in the paper just referenced can be run using the same general process.

1: No Chronological Error
-------------------------

In this section, we run a simple Bayesian Negative-Binomial model that does not account for chronological uncertainty. The objective is to ensure the model proposed in the paper can be used to correctly estimate a target parameter when there is no chronological uncertainty in the response data.

R Requirements
==============

First, we need to load required R libraries.

*Libraries*

``` r
library(nimble)
library(ggplot2)
library(ggpubr)
```

Simulate Data
=============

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
============

As desceribed in the paper, the proposed model is based on a Negative-Binomial regression. That core model has the following form:

$$ \\begin{align}
    y\_n & \\sim NB(e^{r},p\_n), \\label{eq:nb\_reg} \\\\
    r & = \\beta\_0 + \\beta x\_n.
\\end{align} $$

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

In particular, we want to add a set of MCMC monitors (these will store MCMC chains for the relevant variables):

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

2: Radiocarbon-darted Event-Count Model
---------------------------------------

In this section, we introduce chronological uncertainty by turning the calendar dated count series simulated in the previous section into a set of radiocarbon dates and calibrate those dates as would be done in practice.

R Requirements
==============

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

``` r
simc14 <- t(sapply(simdates,calBP.14C))
c14post <- lapply(1:Ndates,function(x)calibrate(simc14[x,1],simc14[x,2],graph=F)$calib)
```

    ## 
    ## min  max prob
    ## 5053     5144    46.7    
    ## 5155     5189    19.3    
    ## 5213     5252    13.7    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    75.4    
    ## 5215     5223    2.2     
    ## 5237     5242    1.3     
    ## 5263     5296    16  
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    33.9    
    ## 5116     5185    39.6    
    ## 5217     5222    1.1     
    ## 5239     5241    0.5     
    ## 5267     5302    20  
    ## 
    ## 
    ## min  max prob
    ## 4979     5009    8.2     
    ## 5035     5069    20.3    
    ## 5109     5123    4.4     
    ## 5169     5171    0.5     
    ## 5181     5275    61.6    
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    33.7    
    ## 5117     5184    39.5    
    ## 5218     5221    0.6     
    ## 5240     5240    0.1     
    ## 5269     5303    21  
    ## 
    ## 
    ## min  max prob
    ## 5321     5333    10.5    
    ## 5348     5353    1.5     
    ## 5361     5365    1   
    ## 5372     5422    62.8    
    ## 5436     5463    19.3    
    ## 
    ## 
    ## min  max prob
    ## 5046     5081    16  
    ## 5103     5137    15.1    
    ## 5162     5203    20  
    ## 5211     5281    43.9    
    ## 
    ## 
    ## min  max prob
    ## 5476     5542    84.3    
    ## 5576     5586    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.9    
    ## 5214     5224    3.2     
    ## 5236     5244    2.3     
    ## 5259     5293    15.6    
    ## 
    ## 
    ## min  max prob
    ## 5319     5332    11  
    ## 5375     5424    63.8    
    ## 5432     5460    20.1    
    ## 
    ## 
    ## min  max prob
    ## 4962     5049    92.4    
    ## 5200     5212    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.4    
    ## 5100     5141    19.1    
    ## 5159     5198    19.4    
    ## 5211     5284    39.1    
    ## 
    ## 
    ## min  max prob
    ## 5066     5111    33.2    
    ## 5121     5169    37.6    
    ## 5173     5180    1.2     
    ## 5273     5303    23  
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.6    
    ## 5099     5142    19.8    
    ## 5159     5197    19.3    
    ## 5211     5284    38.3    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.1    
    ## 5160     5201    19.7    
    ## 5211     5284    39.9    
    ## 
    ## 
    ## min  max prob
    ## 5041     5072    17  
    ## 5107     5127    8   
    ## 5167     5277    69.9    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.2    
    ## 5158     5195    19.1    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5048     5080    15.6    
    ## 5103     5137    16.5    
    ## 5162     5196    19  
    ## 5211     5281    43.8    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5262     5298    17.2    
    ## 
    ## 
    ## min  max prob
    ## 5053     5148    47.8    
    ## 5151     5189    19.5    
    ## 5213     5228    5.8     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.1    
    ## 5096     5144    23.4    
    ## 5157     5192    18.8    
    ## 5212     5286    33.6    
    ## 
    ## 
    ## min  max prob
    ## 5330     5374    36.5    
    ## 5456     5478    17.2    
    ## 5537     5578    41.2    
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18.2    
    ## 5098     5142    22.1    
    ## 5158     5193    19.4    
    ## 5212     5285    35.3    
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    47.9    
    ## 5151     5189    19.5    
    ## 5213     5227    5.6     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 4887     4902    2.7     
    ## 4909     4930    4   
    ## 4958     5046    88.2    
    ## 
    ## 
    ## min  max prob
    ## 5311     5323    33.3    
    ## 5417     5441    61.2    
    ## 
    ## 
    ## min  max prob
    ## 5606     5653    95  
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5103     5138    15.6    
    ## 5162     5282    63  
    ## 
    ## 
    ## min  max prob
    ## 4962     5049    92.4    
    ## 5200     5212    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5043     5073    15.5    
    ## 5106     5131    10.8    
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    73.8    
    ## 5215     5223    2.2     
    ## 5236     5243    1.7     
    ## 5261     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5468     5486    20.2    
    ## 5508     5581    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5931     6004    94.1    
    ## 6088     6092    0.8     
    ## 
    ## 
    ## min  max prob
    ## 4968     5049    90.4    
    ## 5199     5212    4.5     
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5104     5136    14.1    
    ## 5163     5279    65.5    
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5102     5139    16  
    ## 5162     5204    20.2    
    ## 5211     5282    42.3    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    26.2    
    ## 4956     5040    68.7    
    ## 
    ## 
    ## min  max prob
    ## 4982     5005    4.2     
    ## 5037     5070    19  
    ## 5108     5124    5.6     
    ## 5168     5173    1.1     
    ## 5178     5276    65  
    ## 
    ## 
    ## min  max prob
    ## 5475     5547    84.7    
    ## 5574     5584    10.3    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.5    
    ## 5347     5354    2.8     
    ## 5358     5367    3   
    ## 5371     5419    58.7    
    ## 5439     5464    19.7    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    35.3    
    ## 5117     5185    40.5    
    ## 5218     5222    0.9     
    ## 5240     5240    0.2     
    ## 5268     5299    18.2    
    ## 
    ## 
    ## min  max prob
    ## 5042     5073    16  
    ## 5107     5130    9.9     
    ## 5166     5278    68.9    
    ## 
    ## 
    ## min  max prob
    ## 5041     5073    16.5    
    ## 5107     5130    9.3     
    ## 5166     5278    69.1    
    ## 
    ## 
    ## min  max prob
    ## 4988     4992    0.6     
    ## 5038     5079    17.5    
    ## 5104     5136    10.7    
    ## 5163     5279    66.2    
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 4882     4933    20.6    
    ## 4956     5041    74.2    
    ## 
    ## 
    ## min  max prob
    ## 4966     5049    91.7    
    ## 5201     5212    3.2     
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.1    
    ## 5213     5225    4.7     
    ## 5231     5251    5.9     
    ## 5257     5290    15.2    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.4    
    ## 5161     5200    19.5    
    ## 5211     5283    41.3    
    ## 
    ## 
    ## min  max prob
    ## 5323     5334    9.7     
    ## 5344     5415    62.2    
    ## 5442     5466    22.7    
    ## 
    ## 
    ## min  max prob
    ## 5325     5408    69.7    
    ## 5446     5469    25.1    
    ## 
    ## 
    ## min  max prob
    ## 5329     5377    53.2    
    ## 5452     5474    17.8    
    ## 5548     5574    23.9    
    ## 
    ## 
    ## min  max prob
    ## 5046     5080    15.8    
    ## 5103     5137    15.1    
    ## 5162     5204    20.2    
    ## 5211     5281    43.8    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5262     5298    17.2    
    ## 
    ## 
    ## min  max prob
    ## 5066     5112    33.1    
    ## 5120     5169    37.2    
    ## 5172     5181    1.6     
    ## 5220     5220    0.1     
    ## 5272     5304    22.9    
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    66.4    
    ## 5446     5471    24.1    
    ## 5558     5571    4.3     
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    12.7    
    ## 5164     5279    66.7    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.1    
    ## 5345     5416    63.1    
    ## 5442     5465    21.5    
    ## 
    ## 
    ## min  max prob
    ## 4989     4992    0.5     
    ## 5038     5073    17.8    
    ## 5106     5131    8.3     
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.2    
    ## 5102     5139    16.4    
    ## 5162     5202    19.8    
    ## 5211     5282    42.6    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    26.2    
    ## 4956     5040    68.7    
    ## 
    ## 
    ## min  max prob
    ## 4893     4899    0.8     
    ## 4916     4927    1.5     
    ## 4960     5048    91.5    
    ## 5203     5211    1.2     
    ## 
    ## 
    ## min  max prob
    ## 5657     5729    95  
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 4977     5014    15.5    
    ## 5032     5068    21  
    ## 5109     5123    3.8     
    ## 5170     5170    0.2     
    ## 5181     5274    54.5    
    ## 
    ## 
    ## min  max prob
    ## 4970     5051    86  
    ## 5194     5213    8.9     
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5263     5299    17.4    
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.5     
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    35.3    
    ## 5117     5185    40.5    
    ## 5218     5222    0.9     
    ## 5240     5240    0.2     
    ## 5268     5299    18.2    
    ## 
    ## 
    ## min  max prob
    ## 5481     5531    81.6    
    ## 5578     5588    13.4    
    ## 
    ## 
    ## min  max prob
    ## 5048     5086    17.1    
    ## 5101     5141    19  
    ## 5161     5196    19.1    
    ## 5211     5283    39.8    
    ## 
    ## 
    ## min  max prob
    ## 4893     4899    0.8     
    ## 4916     4927    1.5     
    ## 4960     5048    91.5    
    ## 5203     5211    1.2     
    ## 
    ## 
    ## min  max prob
    ## 5041     5073    16.5    
    ## 5107     5130    9.3     
    ## 5166     5278    69.1    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.2    
    ## 5213     5224    3.8     
    ## 5232     5246    3.8     
    ## 5257     5294    16.1    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    1.9     
    ## 5359     5366    1.8     
    ## 5372     5422    61.1    
    ## 5436     5463    19.6    
    ## 
    ## 
    ## min  max prob
    ## 4971     5049    89.8    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5319     5331    10.9    
    ## 5376     5425    64.1    
    ## 5431     5457    20  
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.6    
    ## 5213     5224    3.8     
    ## 5233     5244    3.2     
    ## 5258     5291    15.3    
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    65.5    
    ## 5391     5401    2.9     
    ## 5446     5469    25.3    
    ## 5563     5567    1.3     
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34  
    ## 5116     5186    39.7    
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5041     5072    17  
    ## 5107     5127    8   
    ## 5167     5277    69.9    
    ## 
    ## 
    ## min  max prob
    ## 5335     5344    3   
    ## 5466     5486    19.9    
    ## 5508     5582    72  
    ## 
    ## 
    ## min  max prob
    ## 5067     5111    32.8    
    ## 5121     5168    37.5    
    ## 5174     5179    0.8     
    ## 5274     5304    23.9    
    ## 
    ## 
    ## min  max prob
    ## 5324     5337    10.6    
    ## 5343     5412    60  
    ## 5443     5467    24.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5082    16  
    ## 5102     5138    16  
    ## 5162     5203    20  
    ## 5211     5282    42.9    
    ## 
    ## 
    ## min  max prob
    ## 4893     4899    0.8     
    ## 4916     4927    1.5     
    ## 4960     5048    91.5    
    ## 5203     5211    1.2     
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    34.1    
    ## 5117     5185    39.7    
    ## 5218     5222    0.9     
    ## 5239     5240    0.3     
    ## 5267     5302    19.9    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.1    
    ## 5214     5224    3.1     
    ## 5235     5244    2.4     
    ## 5259     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    17  
    ## 5101     5140    18  
    ## 5161     5198    19.2    
    ## 5211     5283    40.7    
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    47.9    
    ## 5151     5189    19.5    
    ## 5213     5227    5.6     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.2    
    ## 5160     5199    19.4    
    ## 5211     5284    40  
    ## 
    ## 
    ## min  max prob
    ## 4883     4933    18.6    
    ## 4957     5042    76.2    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    41.2    
    ## 
    ## 
    ## min  max prob
    ## 4893     4899    0.8     
    ## 4916     4927    1.5     
    ## 4960     5048    91.5    
    ## 5203     5211    1.2     
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34  
    ## 5116     5186    39.7    
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5607     5654    95  
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5102     5140    17.3    
    ## 5161     5199    19.4    
    ## 5211     5283    41.5    
    ## 
    ## 
    ## min  max prob
    ## 5046     5076    15.1    
    ## 5106     5134    12.6    
    ## 5164     5279    67.1    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.2    
    ## 4956     5041    72.7    
    ## 
    ## 
    ## min  max prob
    ## 4883     4932    18.4    
    ## 4957     5042    76.4    
    ## 
    ## 
    ## min  max prob
    ## 5321     5333    10.4    
    ## 5348     5353    1.6     
    ## 5360     5366    1.6     
    ## 5372     5421    61.8    
    ## 5436     5463    19.4    
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.5    
    ## 5198     5212    5.3     
    ## 
    ## 
    ## min  max prob
    ## 5053     5147    46.6    
    ## 5153     5189    19  
    ## 5213     5253    14.1    
    ## 5256     5288    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5326     5408    69.3    
    ## 5446     5469    24.8    
    ## 5564     5566    0.7     
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5587     5611    93.4    
    ## 5637     5640    1.6     
    ## 
    ## 
    ## min  max prob
    ## 5048     5087    17.2    
    ## 5101     5141    18.7    
    ## 5161     5197    19.1    
    ## 5211     5284    40  
    ## 
    ## 
    ## min  max prob
    ## 4962     5049    92.4    
    ## 5200     5212    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5048     5087    17.2    
    ## 5101     5141    18.7    
    ## 5161     5197    19.1    
    ## 5211     5284    40  
    ## 
    ## 
    ## min  max prob
    ## 5326     5387    65.1    
    ## 5395     5396    0.4     
    ## 5446     5472    23.8    
    ## 5556     5571    5.6     
    ## 
    ## 
    ## min  max prob
    ## 4967     5049    89.5    
    ## 5197     5213    5.3     
    ## 
    ## 
    ## min  max prob
    ## 5481     5532    81.4    
    ## 5577     5588    13.6    
    ## 
    ## 
    ## min  max prob
    ## 5066     5111    33.5    
    ## 5121     5169    37.6    
    ## 5173     5181    1.3     
    ## 5273     5303    22.4    
    ## 
    ## 
    ## min  max prob
    ## 5753     5826    70.7    
    ## 5862     5903    24.1    
    ## 
    ## 
    ## min  max prob
    ## 4989     4992    0.5     
    ## 5038     5073    17.8    
    ## 5106     5131    8.3     
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 4988     4994    0.9     
    ## 5037     5073    18.3    
    ## 5107     5130    7.7     
    ## 5167     5278    68.1    
    ## 
    ## 
    ## min  max prob
    ## 4891     4901    1.5     
    ## 4912     4928    2.5     
    ## 4959     5048    90  
    ## 5204     5210    1   
    ## 
    ## 
    ## min  max prob
    ## 5483     5529    79  
    ## 5578     5588    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    65.5    
    ## 5391     5401    2.9     
    ## 5446     5469    25.3    
    ## 5563     5567    1.3     
    ## 
    ## 
    ## min  max prob
    ## 5661     5704    30.3    
    ## 5706     5748    61.5    
    ## 5834     5841    2.9     
    ## 
    ## 
    ## min  max prob
    ## 5312     5326    22.4    
    ## 5408     5445    72.3    
    ## 
    ## 
    ## min  max prob
    ## 5335     5344    3   
    ## 5466     5486    19.9    
    ## 5508     5582    72  
    ## 
    ## 
    ## min  max prob
    ## 5061     5113    34.1    
    ## 5118     5184    39.7    
    ## 5219     5221    0.5     
    ## 5270     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.1    
    ## 5155     5189    19  
    ## 5213     5254    14.6    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 5050     5092    18.9    
    ## 5097     5143    22.6    
    ## 5157     5193    19  
    ## 5212     5286    34.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.3    
    ## 5102     5139    16.6    
    ## 5162     5201    19.6    
    ## 5211     5282    42.5    
    ## 
    ## 
    ## min  max prob
    ## 5325     5339    11.5    
    ## 5341     5409    58.4    
    ## 5446     5468    25  
    ## 
    ## 
    ## min  max prob
    ## 5047     5084    16.4    
    ## 5102     5139    16.6    
    ## 5161     5201    19.7    
    ## 5211     5282    42.1    
    ## 
    ## 
    ## min  max prob
    ## 4883     4932    18.4    
    ## 4957     5042    76.4    
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 5052     5093    19.3    
    ## 5096     5143    24  
    ## 5157     5191    18.9    
    ## 5212     5287    32.6    
    ## 
    ## 
    ## min  max prob
    ## 5331     5373    25.1    
    ## 5461     5480    17.1    
    ## 5535     5578    52.7    
    ## 
    ## 
    ## min  max prob
    ## 4885     4904    5.4     
    ## 4906     4931    7.4     
    ## 4957     5043    82.2    
    ## 
    ## 
    ## min  max prob
    ## 5471     5490    20.4    
    ## 5500     5556    61.3    
    ## 5569     5584    13  
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18  
    ## 5098     5142    21.6    
    ## 5158     5193    19.2    
    ## 5212     5285    36  
    ## 
    ## 
    ## min  max prob
    ## 4978     5010    9.9     
    ## 5034     5068    20.6    
    ## 5109     5123    4.2     
    ## 5170     5170    0.2     
    ## 5181     5275    60.2    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.2    
    ## 5096     5144    23.5    
    ## 5156     5192    18.8    
    ## 5212     5287    33.3    
    ## 
    ## 
    ## min  max prob
    ## 4885     4903    4.9     
    ## 4907     4931    6.8     
    ## 4958     5043    83.1    
    ## 
    ## 
    ## min  max prob
    ## 5319     5331    10.9    
    ## 5376     5425    64.1    
    ## 5431     5457    20  
    ## 
    ## 
    ## min  max prob
    ## 5474     5494    21.2    
    ## 5496     5549    62.7    
    ## 5573     5584    11  
    ## 
    ## 
    ## min  max prob
    ## 5481     5531    80.7    
    ## 5578     5588    13.9    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    75.4    
    ## 5215     5223    2.2     
    ## 5237     5242    1.3     
    ## 5263     5296    16  
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    34.5    
    ## 5117     5185    40  
    ## 5218     5222    0.9     
    ## 5239     5240    0.3     
    ## 5268     5301    19.4    
    ## 
    ## 
    ## min  max prob
    ## 5607     5654    95  
    ## 
    ## 
    ## min  max prob
    ## 5049     5091    18.5    
    ## 5097     5143    21.8    
    ## 5157     5194    19  
    ## 5212     5286    35.5    
    ## 
    ## 
    ## min  max prob
    ## 5747     5798    30.2    
    ## 5802     5834    23.7    
    ## 5838     5893    41  
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    64.2    
    ## 5391     5402    3.1     
    ## 5446     5470    24.1    
    ## 5560     5570    3.4     
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.7    
    ## 5199     5212    5.2     
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34  
    ## 5116     5186    39.7    
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.5    
    ## 5099     5142    19.5    
    ## 5159     5198    19.3    
    ## 5211     5285    38.6    
    ## 
    ## 
    ## min  max prob
    ## 4965     5049    92  
    ## 5200     5212    3   
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.2    
    ## 4956     5041    72.7    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74.4    
    ## 5216     5223    1.7     
    ## 5237     5242    1.1     
    ## 5264     5299    17.9    
    ## 
    ## 
    ## min  max prob
    ## 4966     5049    91.7    
    ## 5201     5212    3.2     
    ## 
    ## 
    ## min  max prob
    ## 5325     5339    11.4    
    ## 5341     5409    58.5    
    ## 5446     5468    25.1    
    ## 
    ## 
    ## min  max prob
    ## 4988     4994    0.9     
    ## 5037     5073    18.3    
    ## 5107     5130    7.7     
    ## 5167     5278    68.1    
    ## 
    ## 
    ## min  max prob
    ## 5075     5106    25.8    
    ## 5135     5163    32.9    
    ## 5281     5306    36  
    ## 
    ## 
    ## min  max prob
    ## 4888     4902    2.7     
    ## 4909     4930    4.2     
    ## 4958     5045    88  
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    17.9    
    ## 5098     5143    21  
    ## 5158     5194    19  
    ## 5211     5285    36.9    
    ## 
    ## 
    ## min  max prob
    ## 5043     5073    15.5    
    ## 5106     5131    10.8    
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 4971     5049    89.8    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5263     5299    17.4    
    ## 
    ## 
    ## min  max prob
    ## 4966     5049    91.7    
    ## 5201     5212    3.2     
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    27.6    
    ## 4955     5040    67.3    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    33.9    
    ## 5116     5185    39.6    
    ## 5217     5222    1.1     
    ## 5239     5241    0.5     
    ## 5267     5302    20  
    ## 
    ## 
    ## min  max prob
    ## 5321     5333    10.4    
    ## 5348     5353    1.6     
    ## 5360     5366    1.6     
    ## 5372     5421    61.8    
    ## 5436     5463    19.4    
    ## 
    ## 
    ## min  max prob
    ## 5052     5144    44.3    
    ## 5155     5191    18.8    
    ## 5212     5287    31.7    
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.1    
    ## 5395     5396    0.4     
    ## 5446     5472    23.4    
    ## 5554     5572    7.1     
    ## 
    ## 
    ## min  max prob
    ## 5748     5830    60.4    
    ## 5843     5896    34.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.2    
    ## 5160     5199    19.4    
    ## 5211     5284    40  
    ## 
    ## 
    ## min  max prob
    ## 4988     4994    0.9     
    ## 5037     5073    18.3    
    ## 5107     5130    7.7     
    ## 5167     5278    68.1    
    ## 
    ## 
    ## min  max prob
    ## 5661     5704    30.3    
    ## 5706     5748    61.5    
    ## 5834     5841    2.9     
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5135    13  
    ## 5164     5279    66.5    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.2    
    ## 5213     5224    3.8     
    ## 5232     5246    3.8     
    ## 5257     5294    16.1    
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.2    
    ## 5102     5139    16.4    
    ## 5162     5202    19.8    
    ## 5211     5282    42.6    
    ## 
    ## 
    ## min  max prob
    ## 5313     5328    19.3    
    ## 5389     5391    1   
    ## 5401     5447    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5105     5135    13.4    
    ## 5163     5279    66.1    
    ## 
    ## 
    ## min  max prob
    ## 4986     4997    1.7     
    ## 5037     5072    18.5    
    ## 5107     5128    7   
    ## 5167     5277    67.7    
    ## 
    ## 
    ## min  max prob
    ## 5331     5374    28.7    
    ## 5457     5482    18  
    ## 5531     5579    48.3    
    ## 
    ## 
    ## min  max prob
    ## 5046     5084    16.6    
    ## 5102     5139    16.2    
    ## 5161     5207    20.8    
    ## 5211     5282    41.4    
    ## 
    ## 
    ## min  max prob
    ## 5049     5092    18.8    
    ## 5097     5143    21.9    
    ## 5157     5194    19  
    ## 5212     5286    35.3    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.2    
    ## 5096     5144    23.5    
    ## 5156     5192    18.8    
    ## 5212     5287    33.3    
    ## 
    ## 
    ## min  max prob
    ## 5477     5540    84.3    
    ## 5576     5586    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5326     5387    64.1    
    ## 5394     5396    0.6     
    ## 5446     5472    23.5    
    ## 5555     5572    6.7     
    ## 
    ## 
    ## min  max prob
    ## 5053     5148    47.8    
    ## 5151     5189    19.5    
    ## 5213     5228    5.8     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5752     5827    70.3    
    ## 5860     5902    24.6    
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.5     
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5103     5138    15.6    
    ## 5162     5282    63  
    ## 
    ## 
    ## min  max prob
    ## 5469     5487    20.3    
    ## 5507     5564    59.1    
    ## 5566     5582    15.5    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    33.9    
    ## 5116     5185    39.6    
    ## 5217     5222    1.1     
    ## 5239     5241    0.5     
    ## 5267     5302    20  
    ## 
    ## 
    ## min  max prob
    ## 4978     5010    9.9     
    ## 5034     5068    20.6    
    ## 5109     5123    4.2     
    ## 5170     5170    0.2     
    ## 5181     5275    60.2    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.3    
    ## 5116     5186    40  
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5081     5103    14.7    
    ## 5138     5161    20.4    
    ## 5282     5313    59.7    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.5    
    ## 5347     5354    2.6     
    ## 5358     5367    2.8     
    ## 5372     5419    59.3    
    ## 5438     5464    19.8    
    ## 
    ## 
    ## min  max prob
    ## 5046     5076    15.1    
    ## 5105     5134    13.1    
    ## 5164     5279    66.7    
    ## 
    ## 
    ## min  max prob
    ## 5040     5079    17  
    ## 5104     5136    11.5    
    ## 5163     5280    66.4    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5368    8.5     
    ## 5371     5419    55.9    
    ## 5439     5464    20.3    
    ## 
    ## 
    ## min  max prob
    ## 5064     5113    34.4    
    ## 5119     5169    37.3    
    ## 5171     5183    2.5     
    ## 5219     5221    0.4     
    ## 5271     5302    20.3    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 5332     5349    11.4    
    ## 5351     5372    6.9     
    ## 5462     5482    17.9    
    ## 5529     5579    58.5    
    ## 
    ## 
    ## min  max prob
    ## 4893     4899    0.8     
    ## 4916     4927    1.5     
    ## 4960     5048    91.5    
    ## 5203     5211    1.2     
    ## 
    ## 
    ## min  max prob
    ## 5067     5111    32.6    
    ## 5121     5168    37.2    
    ## 5174     5180    1   
    ## 5274     5304    24.1    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10  
    ## 5344     5416    62.7    
    ## 5442     5466    22  
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    33.7    
    ## 5117     5184    39.5    
    ## 5218     5221    0.6     
    ## 5240     5240    0.1     
    ## 5269     5303    21  
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    47.9    
    ## 5151     5189    19.5    
    ## 5213     5227    5.6     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5046     5079    15.6    
    ## 5104     5136    14.4    
    ## 5163     5280    65  
    ## 
    ## 
    ## min  max prob
    ## 5611     5634    18.5    
    ## 5639     5664    48.4    
    ## 5672     5714    27.9    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.8    
    ## 5101     5140    17.9    
    ## 5161     5199    19.4    
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5368    8.5     
    ## 5371     5419    55.9    
    ## 5439     5464    20.3    
    ## 
    ## 
    ## min  max prob
    ## 4892     4900    1.2     
    ## 4913     4928    2.3     
    ## 4959     5047    90.7    
    ## 5205     5210    0.7     
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.1    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5046     5086    17  
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.6    
    ## 5102     5139    16.9    
    ## 5161     5201    19.7    
    ## 5211     5283    41.8    
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    34.7    
    ## 5117     5184    40.1    
    ## 5218     5221    0.7     
    ## 5240     5240    0.1     
    ## 5268     5301    19.3    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.4    
    ## 5122     5168    37.3    
    ## 5175     5177    0.4     
    ## 5274     5304    24.8    
    ## 
    ## 
    ## min  max prob
    ## 4971     5049    89.8    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5327     5379    58.9    
    ## 5449     5473    19.6    
    ## 5551     5573    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.1    
    ## 5160     5201    19.7    
    ## 5211     5284    39.9    
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 5297     5318    95  
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18.1    
    ## 5099     5142    21.6    
    ## 5158     5193    19.4    
    ## 5212     5285    35.9    
    ## 
    ## 
    ## min  max prob
    ## 5066     5112    33.6    
    ## 5120     5169    37.6    
    ## 5173     5181    1.4     
    ## 5272     5303    22.3    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    75.4    
    ## 5215     5223    2.2     
    ## 5237     5242    1.3     
    ## 5263     5296    16  
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5369    10.5    
    ## 5371     5417    53.2    
    ## 5441     5465    21  
    ## 
    ## 
    ## min  max prob
    ## 5325     5339    11.6    
    ## 5341     5409    58.2    
    ## 5446     5468    25  
    ## 
    ## 
    ## min  max prob
    ## 5054     5187    73.6    
    ## 5214     5223    2.6     
    ## 5236     5243    1.8     
    ## 5260     5298    17  
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.3    
    ## 5102     5139    16.6    
    ## 5162     5201    19.6    
    ## 5211     5282    42.5    
    ## 
    ## 
    ## min  max prob
    ## 5319     5333    11.1    
    ## 5350     5350    0.2     
    ## 5373     5425    63.1    
    ## 5431     5461    20.6    
    ## 
    ## 
    ## min  max prob
    ## 5046     5084    16.6    
    ## 5102     5139    16.4    
    ## 5161     5203    20.1    
    ## 5211     5283    41.8    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    1.9     
    ## 5359     5366    1.8     
    ## 5372     5422    61.1    
    ## 5436     5463    19.6    
    ## 
    ## 
    ## min  max prob
    ## 5735     5764    19.9    
    ## 5770     5770    0.1     
    ## 5807     5891    74.9    
    ## 
    ## 
    ## min  max prob
    ## 5732     5761    22.2    
    ## 5820     5888    72.7    
    ## 
    ## 
    ## min  max prob
    ## 5066     5111    32.9    
    ## 5121     5169    37.2    
    ## 5173     5181    1.3     
    ## 5273     5304    23.4    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.2    
    ## 5105     5135    13.7    
    ## 5163     5279    65.9    
    ## 
    ## 
    ## min  max prob
    ## 5319     5332    10.9    
    ## 5374     5424    64.1    
    ## 5432     5461    20  
    ## 
    ## 
    ## min  max prob
    ## 4978     5011    11.6    
    ## 5034     5068    20.9    
    ## 5109     5123    3.9     
    ## 5170     5170    0.1     
    ## 5181     5214    33.6    
    ## 5216     5274    24.7    
    ## 
    ## 
    ## min  max prob
    ## 5729     5758    26.5    
    ## 5823     5884    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.4    
    ## 5122     5168    37.3    
    ## 5175     5177    0.4     
    ## 5274     5304    24.8    
    ## 
    ## 
    ## min  max prob
    ## 4886     4903    3.9     
    ## 4907     4930    5.5     
    ## 4958     5044    85.5    
    ## 
    ## 
    ## min  max prob
    ## 5049     5090    18.1    
    ## 5098     5143    21.1    
    ## 5158     5195    19  
    ## 5211     5286    36.8    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.7    
    ## 5122     5168    37.7    
    ## 5275     5304    24.5    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.5    
    ## 5213     5224    3.5     
    ## 5233     5244    3   
    ## 5258     5294    16  
    ## 
    ## 
    ## min  max prob
    ## 4887     4902    2.7     
    ## 4909     4930    4   
    ## 4958     5046    88.2    
    ## 
    ## 
    ## min  max prob
    ## 5049     5088    17.6    
    ## 5100     5141    20.2    
    ## 5160     5194    19.1    
    ## 5211     5284    38  
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    16.9    
    ## 5101     5141    17.7    
    ## 5161     5202    19.7    
    ## 5211     5284    40.6    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5098     5143    20.5    
    ## 5158     5196    19.1    
    ## 5211     5285    37.4    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 4885     4903    4.9     
    ## 4907     4931    6.8     
    ## 4958     5043    83.1    
    ## 
    ## 
    ## min  max prob
    ## 5658     5728    95  
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    12.7    
    ## 5164     5279    66.7    
    ## 
    ## 
    ## min  max prob
    ## 5064     5113    34.4    
    ## 5119     5169    37.3    
    ## 5171     5183    2.5     
    ## 5219     5221    0.4     
    ## 5271     5302    20.3    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    72.8    
    ## 5214     5224    3.1     
    ## 5234     5244    2.6     
    ## 5259     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5049     5088    17.6    
    ## 5100     5141    20.2    
    ## 5160     5194    19.1    
    ## 5211     5284    38  
    ## 
    ## 
    ## min  max prob
    ## 5325     5409    70  
    ## 5446     5468    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5478     5535    83.4    
    ## 5576     5587    11.4    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    75.5    
    ## 5216     5222    1.5     
    ## 5238     5242    0.9     
    ## 5265     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 4885     4904    5.4     
    ## 4906     4931    7.4     
    ## 4957     5043    82.2    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5051     5090    18.6    
    ## 5097     5143    23.3    
    ## 5158     5191    19  
    ## 5212     5286    33.9    
    ## 
    ## 
    ## min  max prob
    ## 5326     5385    65.5    
    ## 5446     5472    23.7    
    ## 5556     5571    5.7     
    ## 
    ## 
    ## min  max prob
    ## 5047     5084    16.5    
    ## 5102     5139    16.9    
    ## 5161     5200    19.6    
    ## 5211     5282    41.9    
    ## 
    ## 
    ## min  max prob
    ## 4989     4992    0.5     
    ## 5038     5073    17.8    
    ## 5106     5131    8.3     
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    12.7    
    ## 5164     5279    66.7    
    ## 
    ## 
    ## min  max prob
    ## 5089     5097    3.1     
    ## 5143     5155    5.3     
    ## 5287     5317    86.5    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5262     5298    17.2    
    ## 
    ## 
    ## min  max prob
    ## 5926     5954    42.3    
    ## 5957     5989    52.3    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18.1    
    ## 5099     5142    21.2    
    ## 5158     5193    19.2    
    ## 5212     5285    36.4    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.7    
    ## 5213     5224    4.3     
    ## 5231     5250    5.5     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5135    13.2    
    ## 5164     5279    66.4    
    ## 
    ## 
    ## min  max prob
    ## 4885     4903    4.9     
    ## 4907     4931    6.8     
    ## 4958     5043    83.1    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5040     5073    17.1    
    ## 5106     5131    9   
    ## 5166     5278    68.9    
    ## 
    ## 
    ## min  max prob
    ## 4969     5050    88  
    ## 5196     5213    6.8     
    ## 
    ## 
    ## min  max prob
    ## 5744     5773    19.2    
    ## 5778     5796    6.6     
    ## 5804     5892    69  
    ## 
    ## 
    ## min  max prob
    ## 5043     5073    15.5    
    ## 5106     5131    10.8    
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5043     5080    16.4    
    ## 5104     5136    13  
    ## 5163     5280    65.6    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34  
    ## 5116     5186    39.7    
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5596     5624    61.4    
    ## 5626     5644    33.5    
    ## 
    ## 
    ## min  max prob
    ## 4988     4992    0.6     
    ## 5038     5079    17.5    
    ## 5104     5136    10.7    
    ## 5163     5279    66.2    
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5103     5138    15.6    
    ## 5162     5282    63  
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    2.2     
    ## 5359     5366    2.1     
    ## 5372     5420    60.4    
    ## 5437     5464    19.7    
    ## 
    ## 
    ## min  max prob
    ## 5331     5374    25.9    
    ## 5457     5482    18.2    
    ## 5529     5579    50.9    
    ## 
    ## 
    ## min  max prob
    ## 5046     5080    15.8    
    ## 5103     5137    15.1    
    ## 5162     5204    20.2    
    ## 5211     5281    43.8    
    ## 
    ## 
    ## min  max prob
    ## 4969     5050    88  
    ## 5196     5213    6.8     
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.2    
    ## 5158     5195    19.1    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    34.3    
    ## 5116     5185    39.9    
    ## 5217     5222    1.1     
    ## 5239     5241    0.5     
    ## 5266     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 4885     4904    5.4     
    ## 4906     4931    7.4     
    ## 4957     5043    82.2    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74.4    
    ## 5216     5223    1.8     
    ## 5237     5242    1.1     
    ## 5263     5299    17.7    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.6    
    ## 5116     5186    40.1    
    ## 5217     5222    1.2     
    ## 5238     5241    0.7     
    ## 5266     5300    18.3    
    ## 
    ## 
    ## min  max prob
    ## 5335     5344    3   
    ## 5466     5486    19.9    
    ## 5508     5582    72  
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.1    
    ## 5160     5201    19.7    
    ## 5211     5284    39.9    
    ## 
    ## 
    ## min  max prob
    ## 5064     5113    34.4    
    ## 5119     5169    37.3    
    ## 5171     5183    2.5     
    ## 5219     5221    0.4     
    ## 5271     5302    20.3    
    ## 
    ## 
    ## min  max prob
    ## 4886     4903    3.9     
    ## 4907     4930    5.5     
    ## 4958     5044    85.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5084    16.5    
    ## 5102     5139    16.9    
    ## 5161     5200    19.6    
    ## 5211     5282    41.9    
    ## 
    ## 
    ## min  max prob
    ## 4978     5010    9.9     
    ## 5034     5068    20.6    
    ## 5109     5123    4.2     
    ## 5170     5170    0.2     
    ## 5181     5275    60.2    
    ## 
    ## 
    ## min  max prob
    ## 5753     5826    69.8    
    ## 5861     5904    25.1    
    ## 
    ## 
    ## min  max prob
    ## 5472     5491    20.5    
    ## 5499     5554    62  
    ## 5571     5584    12.2    
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    64.2    
    ## 5391     5402    3.1     
    ## 5446     5470    24.1    
    ## 5560     5570    3.4     
    ## 
    ## 
    ## min  max prob
    ## 5044     5074    15.3    
    ## 5106     5132    11.6    
    ## 5165     5278    67.9    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5098     5142    20.3    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.3    
    ## 5116     5186    40  
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 4884     4904    6.5     
    ## 4906     4932    8.8     
    ## 4957     5043    79.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    16.9    
    ## 5101     5141    17.5    
    ## 5161     5203    19.9    
    ## 5211     5283    40.6    
    ## 
    ## 
    ## min  max prob
    ## 5661     5694    16.7    
    ## 5699     5701    0.6     
    ## 5706     5749    64.5    
    ## 5828     5856    13  
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74  
    ## 5216     5223    1.6     
    ## 5238     5242    0.9     
    ## 5264     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    75.5    
    ## 5216     5222    1.5     
    ## 5238     5242    0.9     
    ## 5265     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.3    
    ## 5101     5141    18.5    
    ## 5160     5199    19.4    
    ## 5211     5284    39.8    
    ## 
    ## 
    ## min  max prob
    ## 5040     5073    17.1    
    ## 5106     5131    9   
    ## 5166     5278    68.9    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5134    13.1    
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    70.7    
    ## 5213     5224    4   
    ## 5232     5248    4.4     
    ## 5257     5293    15.8    
    ## 
    ## 
    ## min  max prob
    ## 4978     5010    9.8     
    ## 5034     5070    19.7    
    ## 5108     5124    5.1     
    ## 5168     5173    1.1     
    ## 5178     5276    59.2    
    ## 
    ## 
    ## min  max prob
    ## 5655     5723    95  
    ## 
    ## 
    ## min  max prob
    ## 5052     5145    44.9    
    ## 5155     5190    18.7    
    ## 5213     5288    31.3    
    ## 
    ## 
    ## min  max prob
    ## 4879     4937    30.2    
    ## 4954     4989    25.6    
    ## 4991     5039    39  
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.2    
    ## 5102     5138    16.2    
    ## 5162     5202    19.8    
    ## 5211     5282    42.7    
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    12.7    
    ## 5164     5279    66.7    
    ## 
    ## 
    ## min  max prob
    ## 5064     5113    34.4    
    ## 5119     5169    37.3    
    ## 5171     5183    2.5     
    ## 5219     5221    0.4     
    ## 5271     5302    20.3    
    ## 
    ## 
    ## min  max prob
    ## 5476     5542    84.3    
    ## 5576     5586    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.5     
    ## 
    ## 
    ## min  max prob
    ## 4978     5010    9.8     
    ## 5034     5070    19.7    
    ## 5108     5124    5.1     
    ## 5168     5173    1.1     
    ## 5178     5276    59.2    
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    12.9    
    ## 5164     5279    66.5    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5262     5298    17.2    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.2    
    ## 5213     5224    3.8     
    ## 5232     5246    3.8     
    ## 5257     5294    16.1    
    ## 
    ## 
    ## min  max prob
    ## 5050     5090    18.4    
    ## 5097     5143    22.5    
    ## 5157     5193    19.1    
    ## 5212     5286    34.8    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18.1    
    ## 5099     5142    21.2    
    ## 5158     5193    19.2    
    ## 5212     5285    36.4    
    ## 
    ## 
    ## min  max prob
    ## 5049     5090    18.1    
    ## 5098     5143    21.1    
    ## 5158     5195    19  
    ## 5211     5286    36.8    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.6    
    ## 5099     5142    19.8    
    ## 5159     5197    19.3    
    ## 5211     5284    38.3    
    ## 
    ## 
    ## min  max prob
    ## 5055     5186    75.3    
    ## 5216     5223    1.9     
    ## 5237     5242    1.2     
    ## 5263     5297    16.4    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 4971     5054    78.3    
    ## 5189     5214    15.2    
    ## 5227     5231    0.5     
    ## 5250     5257    0.9     
    ## 
    ## 
    ## min  max prob
    ## 5476     5546    85.2    
    ## 5576     5584    9.7     
    ## 
    ## 
    ## min  max prob
    ## 4884     4904    6.5     
    ## 4906     4932    8.8     
    ## 4957     5043    79.5    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.6    
    ## 5213     5224    3.8     
    ## 5233     5244    3.2     
    ## 5258     5291    15.3    
    ## 
    ## 
    ## min  max prob
    ## 4889     4902    2.1     
    ## 4910     4929    3.2     
    ## 4959     5047    89.7    
    ## 
    ## 
    ## min  max prob
    ## 5474     5548    84.4    
    ## 5574     5584    10.6    
    ## 
    ## 
    ## min  max prob
    ## 4883     4933    18.6    
    ## 4957     5042    76.2    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.8    
    ## 5213     5224    4.3     
    ## 5231     5250    5.4     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    41.2    
    ## 
    ## 
    ## min  max prob
    ## 5300     5319    85.8    
    ## 5423     5433    9.1     
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 5047     5084    16.4    
    ## 5102     5139    16.6    
    ## 5161     5201    19.7    
    ## 5211     5282    42.1    
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    33.8    
    ## 5117     5184    39.6    
    ## 5218     5221    0.7     
    ## 5240     5240    0.1     
    ## 5268     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 4980     5006    5.3     
    ## 5036     5069    19.5    
    ## 5108     5124    5.3     
    ## 5169     5172    0.7     
    ## 5180     5276    64.2    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18  
    ## 5099     5142    21  
    ## 5158     5194    19.3    
    ## 5212     5285    36.7    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.5    
    ## 5099     5142    19.5    
    ## 5159     5198    19.3    
    ## 5211     5285    38.6    
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    34.7    
    ## 5117     5184    40.1    
    ## 5218     5221    0.7     
    ## 5240     5240    0.1     
    ## 5268     5301    19.3    
    ## 
    ## 
    ## min  max prob
    ## 5050     5090    18.4    
    ## 5097     5143    22.5    
    ## 5157     5193    19.1    
    ## 5212     5286    34.8    
    ## 
    ## 
    ## min  max prob
    ## 5907     5940    94  
    ## 5979     5980    0.7     
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5105     5135    13.7    
    ## 5163     5279    65.8    
    ## 
    ## 
    ## min  max prob
    ## 4970     5053    83.6    
    ## 5192     5214    11.4    
    ## 
    ## 
    ## min  max prob
    ## 5326     5408    69.3    
    ## 5446     5469    24.8    
    ## 5564     5566    0.7     
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5262     5298    17.2    
    ## 
    ## 
    ## min  max prob
    ## 4970     5049    89.9    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 4969     5050    88  
    ## 5196     5213    6.8     
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.1    
    ## 5213     5225    4.7     
    ## 5231     5251    5.9     
    ## 5257     5290    15.2    
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.4    
    ## 5161     5200    19.5    
    ## 5211     5283    41.3    
    ## 
    ## 
    ## min  max prob
    ## 5658     5731    95  
    ## 
    ## 
    ## min  max prob
    ## 5656     5722    95  
    ## 
    ## 
    ## min  max prob
    ## 5066     5111    32.9    
    ## 5121     5169    37.2    
    ## 5173     5181    1.3     
    ## 5273     5304    23.4    
    ## 
    ## 
    ## min  max prob
    ## 5470     5488    20.4    
    ## 5506     5562    59.4    
    ## 5566     5583    15.2    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5134    13.1    
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5474     5547    84.4    
    ## 5574     5584    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5592     5620    73.5    
    ## 5627     5643    21.2    
    ## 
    ## 
    ## min  max prob
    ## 5042     5079    16.5    
    ## 5104     5136    12.3    
    ## 5163     5280    66.2    
    ## 
    ## 
    ## min  max prob
    ## 4888     4902    2.7     
    ## 4909     4930    4.2     
    ## 4958     5045    88  
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18  
    ## 5099     5142    21  
    ## 5158     5194    19.3    
    ## 5212     5285    36.7    
    ## 
    ## 
    ## min  max prob
    ## 4887     4903    3.7     
    ## 4908     4930    5.3     
    ## 4958     5044    85.9    
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    64.4    
    ## 5392     5400    2.2     
    ## 5446     5471    24  
    ## 5558     5570    4.3     
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    50.2    
    ## 5151     5188    19.9    
    ## 5213     5224    4.5     
    ## 5232     5249    5.1     
    ## 5257     5289    15.2    
    ## 
    ## 
    ## min  max prob
    ## 5047     5088    17.4    
    ## 5100     5141    18.5    
    ## 5160     5199    19.3    
    ## 5211     5284    39.6    
    ## 
    ## 
    ## min  max prob
    ## 4887     4903    3.7     
    ## 4908     4930    5.3     
    ## 4958     5044    85.9    
    ## 
    ## 
    ## min  max prob
    ## 4979     5009    8.2     
    ## 5035     5069    20.3    
    ## 5109     5123    4.4     
    ## 5169     5171    0.5     
    ## 5181     5275    61.6    
    ## 
    ## 
    ## min  max prob
    ## 5753     5826    70.6    
    ## 5862     5903    24.2    
    ## 
    ## 
    ## min  max prob
    ## 5050     5090    18.4    
    ## 5097     5143    22.5    
    ## 5157     5193    19.1    
    ## 5212     5286    34.8    
    ## 
    ## 
    ## min  max prob
    ## 5754     5826    72.4    
    ## 5864     5868    1.4     
    ## 5871     5903    21  
    ## 
    ## 
    ## min  max prob
    ## 5606     5654    95  
    ## 
    ## 
    ## min  max prob
    ## 5339     5341    0.8     
    ## 5466     5486    20.4    
    ## 5508     5582    73.7    
    ## 
    ## 
    ## min  max prob
    ## 4971     5024    48.3    
    ## 5026     5058    23.3    
    ## 5188     5214    19.4    
    ## 5224     5234    1.6     
    ## 5245     5259    2.4     
    ## 
    ## 
    ## min  max prob
    ## 5046     5081    15.9    
    ## 5103     5138    15.1    
    ## 5162     5281    63.9    
    ## 
    ## 
    ## min  max prob
    ## 5326     5387    65.1    
    ## 5395     5396    0.4     
    ## 5446     5472    23.8    
    ## 5556     5571    5.6     
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 4971     5054    78.3    
    ## 5189     5214    15.2    
    ## 5227     5231    0.5     
    ## 5250     5257    0.9     
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    35.3    
    ## 5117     5185    40.5    
    ## 5218     5222    0.9     
    ## 5240     5240    0.2     
    ## 5268     5299    18.2    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.3    
    ## 5214     5224    2.9     
    ## 5236     5244    2.1     
    ## 5260     5297    16.6    
    ## 
    ## 
    ## min  max prob
    ## 5300     5319    85.8    
    ## 5423     5433    9.1     
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.4    
    ## 5446     5472    23.3    
    ## 5554     5572    7.2     
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    24.7    
    ## 5412     5444    70.1    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.1    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5049     5088    17.8    
    ## 5100     5142    20.7    
    ## 5159     5194    19.3    
    ## 5212     5284    37.1    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.8    
    ## 5213     5224    4.3     
    ## 5231     5250    5.4     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18  
    ## 5098     5142    21.6    
    ## 5158     5193    19.2    
    ## 5212     5285    36  
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5368    8.5     
    ## 5371     5419    55.9    
    ## 5439     5464    20.3    
    ## 
    ## 
    ## min  max prob
    ## 4882     4933    20.6    
    ## 4956     5041    74.2    
    ## 
    ## 
    ## min  max prob
    ## 5313     5327    19.6    
    ## 5390     5391    0.6     
    ## 5402     5447    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.6    
    ## 5099     5142    19.8    
    ## 5159     5197    19.3    
    ## 5211     5284    38.3    
    ## 
    ## 
    ## min  max prob
    ## 4887     4902    2.7     
    ## 4909     4930    4   
    ## 4958     5046    88.2    
    ## 
    ## 
    ## min  max prob
    ## 5325     5408    69.4    
    ## 5446     5469    24.6    
    ## 5564     5567    1   
    ## 
    ## 
    ## min  max prob
    ## 5045     5075    15.1    
    ## 5106     5134    12.6    
    ## 5164     5279    67.2    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    16.9    
    ## 5101     5141    17.5    
    ## 5161     5203    19.9    
    ## 5211     5283    40.6    
    ## 
    ## 
    ## min  max prob
    ## 5729     5758    26.5    
    ## 5823     5884    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    73.9    
    ## 5215     5223    1.9     
    ## 5237     5242    1.1     
    ## 5263     5299    17.9    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.2    
    ## 5096     5144    23.5    
    ## 5156     5192    18.8    
    ## 5212     5287    33.3    
    ## 
    ## 
    ## min  max prob
    ## 5052     5093    19.7    
    ## 5096     5143    24.7    
    ## 5157     5190    19.1    
    ## 5213     5286    31.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5102     5140    17.3    
    ## 5161     5199    19.4    
    ## 5211     5283    41.5    
    ## 
    ## 
    ## min  max prob
    ## 5321     5333    10.6    
    ## 5349     5352    0.8     
    ## 5373     5424    64  
    ## 5433     5462    19.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    70.1    
    ## 5213     5224    4.2     
    ## 5232     5250    5   
    ## 5257     5292    15.6    
    ## 
    ## 
    ## min  max prob
    ## 4967     5049    89.5    
    ## 5197     5213    5.3     
    ## 
    ## 
    ## min  max prob
    ## 5080     5104    17  
    ## 5137     5161    23.2    
    ## 5282     5312    54.7    
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5102     5139    16  
    ## 5162     5204    20.2    
    ## 5211     5282    42.3    
    ## 
    ## 
    ## min  max prob
    ## 5607     5656    95  
    ## 
    ## 
    ## min  max prob
    ## 5660     5735    95  
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.5    
    ## 5198     5212    5.3     
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5102     5139    16  
    ## 5162     5204    20.2    
    ## 5211     5282    42.3    
    ## 
    ## 
    ## min  max prob
    ## 5655     5724    95  
    ## 
    ## 
    ## min  max prob
    ## 5042     5073    16  
    ## 5107     5130    9.9     
    ## 5166     5278    68.9    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 5608     5658    95  
    ## 
    ## 
    ## min  max prob
    ## 5315     5328    17.6    
    ## 5388     5393    2.4     
    ## 5399     5447    74.7    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.6    
    ## 5213     5224    3.8     
    ## 5232     5245    3.6     
    ## 5257     5293    15.8    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.4    
    ## 5214     5224    3.3     
    ## 5233     5244    2.9     
    ## 5258     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    17.9    
    ## 5099     5142    20.8    
    ## 5158     5194    19.2    
    ## 5212     5285    37  
    ## 
    ## 
    ## min  max prob
    ## 5049     5088    17.8    
    ## 5100     5142    20.7    
    ## 5159     5194    19.3    
    ## 5212     5284    37.1    
    ## 
    ## 
    ## min  max prob
    ## 5052     5144    44.1    
    ## 5156     5191    18.7    
    ## 5212     5287    32.1    
    ## 
    ## 
    ## min  max prob
    ## 5046     5086    17  
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 5902     5927    95  
    ## 
    ## 
    ## min  max prob
    ## 5478     5535    83.4    
    ## 5576     5587    11.4    
    ## 
    ## 
    ## min  max prob
    ## 5481     5532    81.4    
    ## 5577     5588    13.6    
    ## 
    ## 
    ## min  max prob
    ## 5594     5622    66.7    
    ## 5626     5644    28.2    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.2    
    ## 5096     5144    23.5    
    ## 5156     5192    18.8    
    ## 5212     5287    33.3    
    ## 
    ## 
    ## min  max prob
    ## 4883     4932    18.4    
    ## 4957     5042    76.4    
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 5476     5542    84.3    
    ## 5576     5586    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.3    
    ## 5102     5139    16.6    
    ## 5162     5201    19.6    
    ## 5211     5282    42.5    
    ## 
    ## 
    ## min  max prob
    ## 5052     5093    19.7    
    ## 5096     5143    24.7    
    ## 5157     5190    19.1    
    ## 5213     5286    31.4    
    ## 
    ## 
    ## min  max prob
    ## 5661     5704    23.1    
    ## 5706     5749    64.2    
    ## 5830     5844    7.1     
    ## 5849     5850    0.4     
    ## 
    ## 
    ## min  max prob
    ## 5655     5724    95  
    ## 
    ## 
    ## min  max prob
    ## 4970     5049    89.9    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5325     5410    70.1    
    ## 5445     5469    24.8    
    ## 
    ## 
    ## min  max prob
    ## 4969     5050    88  
    ## 5196     5213    6.8     
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.7    
    ## 5155     5189    19.3    
    ## 5213     5252    13.7    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    64.4    
    ## 5392     5400    2.2     
    ## 5446     5471    24  
    ## 5558     5570    4.3     
    ## 
    ## 
    ## min  max prob
    ## 5482     5530    79.8    
    ## 5578     5588    15  
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    68.8    
    ## 5213     5225    4.9     
    ## 5231     5251    6.2     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5054     5187    73.6    
    ## 5214     5223    2.6     
    ## 5236     5243    1.8     
    ## 5260     5298    17  
    ## 
    ## 
    ## min  max prob
    ## 5052     5144    44.1    
    ## 5156     5191    18.7    
    ## 5212     5287    32.1    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    26.2    
    ## 4956     5040    68.7    
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    66.4    
    ## 5446     5471    24.1    
    ## 5558     5571    4.3     
    ## 
    ## 
    ## min  max prob
    ## 4967     5049    91.1    
    ## 5200     5212    3.8     
    ## 
    ## 
    ## min  max prob
    ## 4976     5016    22.6    
    ## 5031     5066    22.2    
    ## 5111     5122    2.5     
    ## 5183     5214    30.6    
    ## 5219     5272    17.2    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.3    
    ## 5116     5186    40  
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    66.4    
    ## 5446     5471    24.1    
    ## 5558     5571    4.3     
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.6    
    ## 5116     5186    40.1    
    ## 5217     5222    1.2     
    ## 5238     5241    0.7     
    ## 5266     5300    18.3    
    ## 
    ## 
    ## min  max prob
    ## 5474     5547    84.3    
    ## 5574     5584    10.4    
    ## 
    ## 
    ## min  max prob
    ## 5049     5090    18.1    
    ## 5098     5143    21.1    
    ## 5158     5195    19.1    
    ## 5212     5286    36.7    
    ## 
    ## 
    ## min  max prob
    ## 4979     5009    8.2     
    ## 5035     5069    20.3    
    ## 5109     5123    4.4     
    ## 5169     5171    0.5     
    ## 5181     5275    61.6    
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.2    
    ## 5102     5138    16.2    
    ## 5162     5202    19.8    
    ## 5211     5282    42.7    
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.7    
    ## 5199     5212    5.2     
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.1    
    ## 5395     5396    0.4     
    ## 5446     5472    23.4    
    ## 5554     5572    7.1     
    ## 
    ## 
    ## min  max prob
    ## 5655     5724    95  
    ## 
    ## 
    ## min  max prob
    ## 4982     5005    4.2     
    ## 5037     5070    19  
    ## 5108     5124    5.6     
    ## 5168     5173    1.1     
    ## 5178     5276    65  
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    47.9    
    ## 5151     5189    19.5    
    ## 5213     5227    5.6     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 4971     5054    78.3    
    ## 5189     5214    15.2    
    ## 5227     5231    0.5     
    ## 5250     5257    0.9     
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5135    13.2    
    ## 5164     5279    66.4    
    ## 
    ## 
    ## min  max prob
    ## 5317     5328    13.2    
    ## 5384     5448    81.5    
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5104     5135    14  
    ## 5163     5209    21.1    
    ## 5211     5279    44.4    
    ## 
    ## 
    ## min  max prob
    ## 5663     5674    3.7     
    ## 5679     5686    1.6     
    ## 5710     5753    58.1    
    ## 5826     5877    31.7    
    ## 
    ## 
    ## min  max prob
    ## 5046     5084    16.6    
    ## 5102     5139    16.2    
    ## 5161     5207    20.8    
    ## 5211     5282    41.4    
    ## 
    ## 
    ## min  max prob
    ## 5661     5737    95  
    ## 
    ## 
    ## min  max prob
    ## 5049     5091    18.5    
    ## 5097     5143    21.8    
    ## 5157     5194    19  
    ## 5212     5286    35.5    
    ## 
    ## 
    ## min  max prob
    ## 5468     5486    20.2    
    ## 5508     5581    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5319     5330    10.8    
    ## 5376     5425    64.1    
    ## 5431     5455    20  
    ## 
    ## 
    ## min  max prob
    ## 4971     5049    89.8    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 4978     5011    11.6    
    ## 5034     5068    20.9    
    ## 5109     5123    3.9     
    ## 5170     5170    0.1     
    ## 5181     5214    33.6    
    ## 5216     5274    24.7    
    ## 
    ## 
    ## min  max prob
    ## 4885     4903    4.9     
    ## 4907     4931    6.8     
    ## 4958     5043    83.1    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    1.9     
    ## 5360     5366    1.6     
    ## 5372     5421    61.5    
    ## 5437     5463    19.3    
    ## 
    ## 
    ## min  max prob
    ## 5055     5186    75.3    
    ## 5216     5223    1.9     
    ## 5237     5242    1.2     
    ## 5263     5297    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    47.9    
    ## 5151     5189    19.5    
    ## 5213     5227    5.6     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5042     5073    16  
    ## 5107     5130    9.9     
    ## 5166     5278    68.9    
    ## 
    ## 
    ## min  max prob
    ## 5049     5088    17.6    
    ## 5100     5141    20.1    
    ## 5160     5194    19.1    
    ## 5211     5284    38.2    
    ## 
    ## 
    ## min  max prob
    ## 5319     5330    10.8    
    ## 5376     5425    64.1    
    ## 5431     5455    20  
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    33.9    
    ## 5116     5185    39.5    
    ## 5217     5222    1.1     
    ## 5238     5241    0.6     
    ## 5266     5302    19.8    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.4    
    ## 5161     5200    19.5    
    ## 5211     5283    41.3    
    ## 
    ## 
    ## min  max prob
    ## 5065     5112    33.3    
    ## 5119     5169    37.1    
    ## 5171     5183    2.2     
    ## 5220     5220    0.1     
    ## 5271     5303    22.2    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    73.8    
    ## 5215     5223    2.2     
    ## 5236     5243    1.7     
    ## 5261     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5311     5323    33.3    
    ## 5417     5441    61.2    
    ## 
    ## 
    ## min  max prob
    ## 4887     4902    2.7     
    ## 4909     4930    4   
    ## 4958     5046    88.2    
    ## 
    ## 
    ## min  max prob
    ## 5480     5534    82.6    
    ## 5577     5588    12.2    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    41.2    
    ## 
    ## 
    ## min  max prob
    ## 5042     5079    16.5    
    ## 5104     5136    12.3    
    ## 5163     5280    66.2    
    ## 
    ## 
    ## min  max prob
    ## 5306     5323    52.2    
    ## 5420     5439    42.3    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.2    
    ## 5160     5199    19.4    
    ## 5211     5284    40  
    ## 
    ## 
    ## min  max prob
    ## 4988     4994    0.9     
    ## 5037     5073    18.3    
    ## 5107     5130    7.7     
    ## 5167     5278    68.1    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5098     5142    20.3    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5049     5088    17.6    
    ## 5100     5141    20.1    
    ## 5160     5194    19.1    
    ## 5211     5284    38.2    
    ## 
    ## 
    ## min  max prob
    ## 5651     5720    95  
    ## 
    ## 
    ## min  max prob
    ## 5047     5088    17.5    
    ## 5100     5142    18.8    
    ## 5159     5199    19.4    
    ## 5211     5284    39.2    
    ## 
    ## 
    ## min  max prob
    ## 5469     5486    19.9    
    ## 5508     5582    74.9    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5135    13.5    
    ## 5164     5279    66.1    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74.4    
    ## 5216     5223    1.7     
    ## 5237     5242    1.1     
    ## 5264     5299    17.9    
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    73.8    
    ## 5215     5223    2.2     
    ## 5236     5243    1.7     
    ## 5261     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.2    
    ## 5158     5195    19.1    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 4886     4903    3.9     
    ## 4907     4930    5.5     
    ## 4958     5044    85.5    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.2    
    ## 5213     5224    3.8     
    ## 5232     5246    3.8     
    ## 5257     5294    16.1    
    ## 
    ## 
    ## min  max prob
    ## 5597     5644    95  
    ## 
    ## 
    ## min  max prob
    ## 4970     5051    86  
    ## 5194     5213    8.9     
    ## 
    ## 
    ## min  max prob
    ## 5329     5377    53.2    
    ## 5452     5474    17.8    
    ## 5548     5574    23.9    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.3    
    ## 5122     5168    37.2    
    ## 5175     5178    0.5     
    ## 5274     5304    24.9    
    ## 
    ## 
    ## min  max prob
    ## 5735     5764    20  
    ## 5807     5891    74.9    
    ## 
    ## 
    ## min  max prob
    ## 4968     5049    90.4    
    ## 5199     5212    4.5     
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.8    
    ## 5213     5224    4.4     
    ## 5231     5250    5.5     
    ## 5257     5290    15.2    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.2    
    ## 5158     5195    19.1    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5744     5773    19.2    
    ## 5778     5796    6.7     
    ## 5804     5892    68.8    
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.1    
    ## 5395     5396    0.4     
    ## 5446     5472    23.4    
    ## 5554     5572    7.1     
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5354    3.7     
    ## 5356     5368    4.6     
    ## 5371     5418    56.2    
    ## 5440     5464    20.2    
    ## 
    ## 
    ## min  max prob
    ## 5483     5529    79  
    ## 5578     5588    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74  
    ## 5216     5223    1.6     
    ## 5238     5242    0.9     
    ## 5264     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.4     
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.3    
    ## 5116     5186    40  
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18  
    ## 5099     5142    21  
    ## 5158     5194    19.3    
    ## 5212     5285    36.7    
    ## 
    ## 
    ## min  max prob
    ## 5474     5547    84.4    
    ## 5574     5584    10.5    
    ## 
    ## 
    ## min  max prob
    ## 4970     5049    89.9    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    74.1    
    ## 5215     5223    2.1     
    ## 5237     5243    1.4     
    ## 5262     5298    17.2    
    ## 
    ## 
    ## min  max prob
    ## 5475     5547    84.7    
    ## 5574     5584    10.3    
    ## 
    ## 
    ## min  max prob
    ## 4880     4935    25.3    
    ## 4956     5040    69.4    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    33.9    
    ## 5117     5184    39.4    
    ## 5218     5222    0.8     
    ## 5240     5240    0.1     
    ## 5268     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.5    
    ## 5213     5224    3.9     
    ## 5233     5244    3.3     
    ## 5258     5291    15.3    
    ## 
    ## 
    ## min  max prob
    ## 5046     5081    15.9    
    ## 5103     5138    15.1    
    ## 5162     5281    63.9    
    ## 
    ## 
    ## min  max prob
    ## 5658     5728    95  
    ## 
    ## 
    ## min  max prob
    ## 5061     5113    34.1    
    ## 5118     5184    39.7    
    ## 5219     5221    0.5     
    ## 5270     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 4988     4992    0.6     
    ## 5038     5079    17.5    
    ## 5104     5136    10.7    
    ## 5163     5279    66.2    
    ## 
    ## 
    ## min  max prob
    ## 4891     4901    1.5     
    ## 4912     4928    2.5     
    ## 4959     5048    90  
    ## 5204     5210    1   
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.4    
    ## 5446     5472    23.3    
    ## 5554     5572    7.2     
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.4    
    ## 5395     5396    0.4     
    ## 5446     5472    23.6    
    ## 5555     5572    6.5     
    ## 
    ## 
    ## min  max prob
    ## 5311     5323    33.3    
    ## 5417     5441    61.2    
    ## 
    ## 
    ## min  max prob
    ## 5078     5104    19.4    
    ## 5137     5162    26  
    ## 5282     5310    49.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.6    
    ## 5213     5224    3.8     
    ## 5233     5244    3.2     
    ## 5258     5291    15.3    
    ## 
    ## 
    ## min  max prob
    ## 5040     5079    17  
    ## 5104     5136    11.5    
    ## 5163     5280    66.4    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.6    
    ## 5213     5224    3.8     
    ## 5232     5245    3.6     
    ## 5257     5293    15.8    
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18.2    
    ## 5098     5142    22.1    
    ## 5158     5193    19.4    
    ## 5212     5285    35.3    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    75.4    
    ## 5215     5223    2.2     
    ## 5237     5242    1.3     
    ## 5263     5296    16  
    ## 
    ## 
    ## min  max prob
    ## 5478     5535    83.1    
    ## 5576     5587    11.7    
    ## 
    ## 
    ## min  max prob
    ## 5661     5742    95  
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.3    
    ## 5102     5139    16.6    
    ## 5162     5201    19.6    
    ## 5211     5282    42.5    
    ## 
    ## 
    ## min  max prob
    ## 4973     5020    39.7    
    ## 5027     5061    23.2    
    ## 5114     5118    0.6     
    ## 5186     5214    23.8    
    ## 5222     5237    3   
    ## 5242     5264    4.6     
    ## 
    ## 
    ## min  max prob
    ## 4970     5049    89.9    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5049     5091    18.5    
    ## 5097     5143    21.8    
    ## 5157     5194    19  
    ## 5212     5286    35.5    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.1    
    ## 5213     5225    4.7     
    ## 5231     5251    5.9     
    ## 5257     5290    15.2    
    ## 
    ## 
    ## min  max prob
    ## 5614     5629    8.5     
    ## 5642     5716    86.3    
    ## 
    ## 
    ## min  max prob
    ## 5317     5328    13.2    
    ## 5384     5448    81.5    
    ## 
    ## 
    ## min  max prob
    ## 5476     5542    84.3    
    ## 5576     5586    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5658     5731    95  
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    62.3    
    ## 5446     5473    22.6    
    ## 5552     5573    10.1    
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 5326     5387    64.1    
    ## 5394     5396    0.6     
    ## 5446     5472    23.5    
    ## 5555     5572    6.7     
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    2.4     
    ## 5358     5367    2.7     
    ## 5372     5419    59.4    
    ## 5438     5464    19.7    
    ## 
    ## 
    ## min  max prob
    ## 5049     5087    17.2    
    ## 5101     5141    19.4    
    ## 5160     5195    19.2    
    ## 5211     5284    39.1    
    ## 
    ## 
    ## min  max prob
    ## 5587     5602    95  
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.4    
    ## 5214     5224    3.3     
    ## 5233     5244    2.9     
    ## 5258     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5098     5142    20.3    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.7    
    ## 5199     5212    5.2     
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.1    
    ## 5155     5189    19  
    ## 5213     5254    14.6    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18  
    ## 5099     5142    21.4    
    ## 5159     5193    19.2    
    ## 5212     5285    36.3    
    ## 
    ## 
    ## min  max prob
    ## 5049     5091    18.5    
    ## 5097     5143    21.8    
    ## 5157     5194    19  
    ## 5212     5286    35.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    17  
    ## 5101     5141    18  
    ## 5161     5199    19.3    
    ## 5211     5283    40.6    
    ## 
    ## 
    ## min  max prob
    ## 5312     5326    22.2    
    ## 5408     5446    72.6    
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.4     
    ## 
    ## 
    ## min  max prob
    ## 4968     5049    90.4    
    ## 5199     5212    4.5     
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.5    
    ## 5213     5224    3.9     
    ## 5233     5244    3.3     
    ## 5258     5291    15.3    
    ## 
    ## 
    ## min  max prob
    ## 4969     5050    88  
    ## 5196     5213    6.8     
    ## 
    ## 
    ## min  max prob
    ## 5738     5771    19.8    
    ## 5784     5786    0.5     
    ## 5806     5891    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5050     5093    19  
    ## 5096     5144    22.8    
    ## 5157     5193    18.8    
    ## 5212     5286    34.4    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    34.1    
    ## 5117     5185    39.7    
    ## 5218     5222    0.9     
    ## 5239     5240    0.3     
    ## 5267     5302    19.9    
    ## 
    ## 
    ## min  max prob
    ## 5040     5079    17  
    ## 5104     5136    11.5    
    ## 5163     5280    66.4    
    ## 
    ## 
    ## min  max prob
    ## 4971     5024    48.3    
    ## 5026     5058    23.3    
    ## 5188     5214    19.4    
    ## 5224     5234    1.6     
    ## 5245     5259    2.4     
    ## 
    ## 
    ## min  max prob
    ## 5605     5652    95  
    ## 
    ## 
    ## min  max prob
    ## 5042     5079    16.5    
    ## 5104     5136    12.3    
    ## 5163     5280    66.2    
    ## 
    ## 
    ## min  max prob
    ## 5065     5112    33.3    
    ## 5119     5169    37.1    
    ## 5171     5183    2.2     
    ## 5220     5220    0.1     
    ## 5271     5303    22.2    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.7    
    ## 5213     5224    4.3     
    ## 5231     5250    5.5     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 4986     4997    1.7     
    ## 5037     5072    18.5    
    ## 5107     5128    7   
    ## 5167     5277    67.7    
    ## 
    ## 
    ## min  max prob
    ## 5657     5727    95  
    ## 
    ## 
    ## min  max prob
    ## 5748     5831    58.9    
    ## 5842     5895    35.9    
    ## 
    ## 
    ## min  max prob
    ## 5041     5073    16.5    
    ## 5107     5130    9.3     
    ## 5166     5278    69.1    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.5    
    ## 5099     5142    19.5    
    ## 5159     5198    19.3    
    ## 5211     5285    38.6    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    35.3    
    ## 5117     5185    40.5    
    ## 5218     5222    0.9     
    ## 5240     5240    0.2     
    ## 5268     5299    18.2    
    ## 
    ## 
    ## min  max prob
    ## 5046     5084    16.6    
    ## 5102     5139    16.2    
    ## 5161     5207    20.8    
    ## 5211     5282    41.4    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34  
    ## 5116     5186    39.7    
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5600     5647    95  
    ## 
    ## 
    ## min  max prob
    ## 5319     5330    10.8    
    ## 5376     5425    64.1    
    ## 5431     5455    20  
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.1    
    ## 5214     5224    3.1     
    ## 5235     5244    2.4     
    ## 5259     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 4884     4904    6.5     
    ## 4906     4932    8.8     
    ## 4957     5043    79.5    
    ## 
    ## 
    ## min  max prob
    ## 4884     4904    6.5     
    ## 4906     4932    8.8     
    ## 4957     5043    79.5    
    ## 
    ## 
    ## min  max prob
    ## 5751     5829    68.4    
    ## 5856     5899    26.5    
    ## 
    ## 
    ## min  max prob
    ## 5049     5090    18.1    
    ## 5098     5143    21.1    
    ## 5158     5195    19  
    ## 5211     5286    36.8    
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 4975     5018    31  
    ## 5030     5064    22.7    
    ## 5112     5120    1.5     
    ## 5185     5214    27.6    
    ## 5221     5239    4.7     
    ## 5241     5270    7.5     
    ## 
    ## 
    ## min  max prob
    ## 5744     5773    19.2    
    ## 5778     5796    6.9     
    ## 5803     5892    68.8    
    ## 
    ## 
    ## min  max prob
    ## 4885     4904    6.2     
    ## 4906     4931    8.4     
    ## 4957     5043    80.2    
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5135    13  
    ## 5164     5279    66.5    
    ## 
    ## 
    ## min  max prob
    ## 5753     5826    71.5    
    ## 5864     5903    23.3    
    ## 
    ## 
    ## min  max prob
    ## 5048     5080    15.6    
    ## 5103     5137    16.5    
    ## 5162     5196    19  
    ## 5211     5281    43.8    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 5081     5103    14.7    
    ## 5138     5161    20.4    
    ## 5282     5313    59.7    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.3    
    ## 5096     5144    23.8    
    ## 5156     5191    18.8    
    ## 5212     5287    33  
    ## 
    ## 
    ## min  max prob
    ## 5053     5146    45.9    
    ## 5153     5189    18.9    
    ## 5213     5288    30.2    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    73.8    
    ## 5215     5223    2.2     
    ## 5236     5243    1.7     
    ## 5261     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5659     5732    95  
    ## 
    ## 
    ## min  max prob
    ## 5043     5080    16.4    
    ## 5104     5136    13  
    ## 5163     5280    65.6    
    ## 
    ## 
    ## min  max prob
    ## 5731     5762    22.6    
    ## 5810     5814    1   
    ## 5816     5888    71.3    
    ## 
    ## 
    ## min  max prob
    ## 5472     5492    20.9    
    ## 5498     5552    62.5    
    ## 5572     5584    11.6    
    ## 
    ## 
    ## min  max prob
    ## 5326     5405    68.1    
    ## 5446     5469    24.1    
    ## 5561     5569    2.7     
    ## 
    ## 
    ## min  max prob
    ## 5052     5145    45.1    
    ## 5155     5190    18.6    
    ## 5213     5288    31  
    ## 
    ## 
    ## min  max prob
    ## 5657     5728    95  
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5098     5142    20.3    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5332     5348    6.9     
    ## 5353     5363    2.1     
    ## 5464     5484    19  
    ## 5510     5523    3.1     
    ## 5526     5580    63.8    
    ## 
    ## 
    ## min  max prob
    ## 4980     5007    5.9     
    ## 5036     5071    18.4    
    ## 5107     5127    6.8     
    ## 5167     5277    63.9    
    ## 
    ## 
    ## min  max prob
    ## 5061     5113    34.9    
    ## 5118     5184    40.2    
    ## 5219     5221    0.5     
    ## 5269     5301    19.3    
    ## 
    ## 
    ## min  max prob
    ## 5078     5104    19.4    
    ## 5137     5162    26  
    ## 5282     5310    49.6    
    ## 
    ## 
    ## min  max prob
    ## 5061     5113    34.1    
    ## 5118     5184    39.7    
    ## 5219     5221    0.5     
    ## 5270     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5752     5827    70.9    
    ## 5860     5900    23.8    
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18  
    ## 5099     5142    21.4    
    ## 5159     5193    19.2    
    ## 5212     5285    36.3    
    ## 
    ## 
    ## min  max prob
    ## 4986     4997    1.7     
    ## 5037     5072    18.5    
    ## 5107     5128    7   
    ## 5167     5277    67.7    
    ## 
    ## 
    ## min  max prob
    ## 5046     5076    15.1    
    ## 5106     5134    13.1    
    ## 5164     5204    19.8    
    ## 5211     5279    46.9    
    ## 
    ## 
    ## min  max prob
    ## 5050     5093    19  
    ## 5096     5144    22.8    
    ## 5157     5193    18.8    
    ## 5212     5286    34.4    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.2    
    ## 5096     5144    23.5    
    ## 5156     5192    18.8    
    ## 5212     5287    33.3    
    ## 
    ## 
    ## min  max prob
    ## 5661     5747    92.8    
    ## 5836     5841    2   
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    68.8    
    ## 5213     5225    4.9     
    ## 5231     5251    6.2     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5328     5378    56.5    
    ## 5450     5474    18.9    
    ## 5550     5573    19.6    
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.7    
    ## 5199     5212    5.2     
    ## 
    ## 
    ## min  max prob
    ## 4966     5049    91.7    
    ## 5201     5212    3.2     
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.2    
    ## 5213     5224    3.8     
    ## 5232     5246    3.8     
    ## 5257     5294    16.1    
    ## 
    ## 
    ## min  max prob
    ## 5047     5082    16  
    ## 5102     5138    16.1    
    ## 5162     5202    19.8    
    ## 5211     5282    43  
    ## 
    ## 
    ## min  max prob
    ## 4882     4933    20.6    
    ## 4956     5041    74.2    
    ## 
    ## 
    ## min  max prob
    ## 5061     5113    34.1    
    ## 5118     5184    39.7    
    ## 5219     5221    0.5     
    ## 5270     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.3    
    ## 5096     5144    23.8    
    ## 5156     5191    18.8    
    ## 5212     5287    33  
    ## 
    ## 
    ## min  max prob
    ## 5075     5106    25.8    
    ## 5135     5163    32.9    
    ## 5281     5306    36  
    ## 
    ## 
    ## min  max prob
    ## 5606     5654    95  
    ## 
    ## 
    ## min  max prob
    ## 5469     5487    20.3    
    ## 5507     5564    59.1    
    ## 5566     5582    15.5    
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    12.9    
    ## 5164     5279    66.5    
    ## 
    ## 
    ## min  max prob
    ## 4971     5054    78.3    
    ## 5189     5214    15.2    
    ## 5227     5231    0.5     
    ## 5250     5257    0.9     
    ## 
    ## 
    ## min  max prob
    ## 5606     5653    95  
    ## 
    ## 
    ## min  max prob
    ## 5070     5109    31.3    
    ## 5126     5166    36.9    
    ## 5277     5304    26.8    
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    70.7    
    ## 5213     5224    4   
    ## 5232     5248    4.4     
    ## 5257     5293    15.8    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.1    
    ## 5213     5225    4.7     
    ## 5231     5251    5.9     
    ## 5257     5290    15.2    
    ## 
    ## 
    ## min  max prob
    ## 4977     5014    15.5    
    ## 5032     5068    21  
    ## 5109     5123    3.8     
    ## 5170     5170    0.2     
    ## 5181     5274    54.5    
    ## 
    ## 
    ## min  max prob
    ## 4971     5049    89.8    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 5318     5330    11  
    ## 5376     5427    63.4    
    ## 5431     5455    20.4    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.8    
    ## 5213     5224    3.6     
    ## 5232     5245    3.4     
    ## 5258     5295    16.1    
    ## 
    ## 
    ## min  max prob
    ## 5658     5730    95  
    ## 
    ## 
    ## min  max prob
    ## 4892     4900    1.2     
    ## 4913     4928    2.3     
    ## 4959     5047    90.7    
    ## 5205     5210    0.7     
    ## 
    ## 
    ## min  max prob
    ## 4882     4933    20.6    
    ## 4956     5041    74.2    
    ## 
    ## 
    ## min  max prob
    ## 4988     4992    0.6     
    ## 5038     5079    17.5    
    ## 5104     5136    10.7    
    ## 5163     5279    66.2    
    ## 
    ## 
    ## min  max prob
    ## 5658     5730    95  
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.7    
    ## 5199     5212    5.2     
    ## 
    ## 
    ## min  max prob
    ## 4888     4902    2.7     
    ## 4909     4930    4.2     
    ## 4958     5045    88  
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    73.8    
    ## 5215     5223    2.2     
    ## 5236     5243    1.7     
    ## 5261     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 4883     4933    18.6    
    ## 4957     5042    76.2    
    ## 
    ## 
    ## min  max prob
    ## 5077     5105    23.3    
    ## 5136     5163    30.9    
    ## 5281     5308    40.6    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    33.9    
    ## 5117     5184    39.4    
    ## 5218     5222    0.8     
    ## 5240     5240    0.1     
    ## 5268     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.1    
    ## 5155     5189    19  
    ## 5213     5254    14.6    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    66.1    
    ## 5447     5471    23.2    
    ## 5557     5571    5.6     
    ## 
    ## 
    ## min  max prob
    ## 4921     4926    0.6     
    ## 4961     5050    90.9    
    ## 5196     5213    3.5     
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    17.9    
    ## 5098     5143    21  
    ## 5158     5194    19  
    ## 5211     5285    36.9    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18.1    
    ## 5099     5142    21.2    
    ## 5158     5193    19.2    
    ## 5212     5285    36.4    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.6    
    ## 5116     5186    40.1    
    ## 5217     5222    1.2     
    ## 5238     5241    0.7     
    ## 5266     5300    18.3    
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    24.7    
    ## 5412     5444    70.1    
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 4971     5024    48.3    
    ## 5026     5058    23.3    
    ## 5188     5214    19.4    
    ## 5224     5234    1.6     
    ## 5245     5259    2.4     
    ## 
    ## 
    ## min  max prob
    ## 5319     5333    11.1    
    ## 5350     5350    0.2     
    ## 5373     5425    63.1    
    ## 5431     5461    20.6    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.6    
    ## 5116     5186    40.1    
    ## 5217     5222    1.2     
    ## 5238     5241    0.7     
    ## 5266     5300    18.3    
    ## 
    ## 
    ## min  max prob
    ## 5044     5076    15.5    
    ## 5106     5134    12.3    
    ## 5164     5279    67.1    
    ## 
    ## 
    ## min  max prob
    ## 5045     5076    15.3    
    ## 5105     5134    12.8    
    ## 5164     5279    66.7    
    ## 
    ## 
    ## min  max prob
    ## 5044     5075    15.4    
    ## 5106     5134    12.1    
    ## 5164     5279    67.5    
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 5066     5111    32.9    
    ## 5121     5169    37.2    
    ## 5173     5181    1.3     
    ## 5273     5304    23.4    
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5103     5138    15.6    
    ## 5162     5282    63  
    ## 
    ## 
    ## min  max prob
    ## 5327     5380    60.4    
    ## 5448     5473    20.7    
    ## 5552     5573    13.7    
    ## 
    ## 
    ## min  max prob
    ## 5604     5651    95  
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5105     5135    13.4    
    ## 5163     5279    66.1    
    ## 
    ## 
    ## min  max prob
    ## 4880     4935    25.3    
    ## 4956     5040    69.4    
    ## 
    ## 
    ## min  max prob
    ## 5325     5338    10.9    
    ## 5342     5409    58.5    
    ## 5445     5468    25.4    
    ## 
    ## 
    ## min  max prob
    ## 5468     5486    20.2    
    ## 5508     5581    74.4    
    ## 
    ## 
    ## min  max prob
    ## 5471     5489    20.3    
    ## 5501     5557    61.3    
    ## 5568     5583    13.2    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.4    
    ## 5214     5224    3.3     
    ## 5233     5244    2.9     
    ## 5258     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5044     5072    15.2    
    ## 5107     5129    10.1    
    ## 5166     5277    69.5    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.1    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    26.2    
    ## 4956     5040    68.7    
    ## 
    ## 
    ## min  max prob
    ## 5320     5333    10.8    
    ## 5350     5350    0.2     
    ## 5373     5424    64.2    
    ## 5433     5462    19.7    
    ## 
    ## 
    ## min  max prob
    ## 5325     5338    11  
    ## 5342     5409    58.4    
    ## 5445     5468    25.4    
    ## 
    ## 
    ## min  max prob
    ## 5324     5337    10.5    
    ## 5342     5413    60.3    
    ## 5443     5467    23.9    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    34.5    
    ## 5117     5185    40  
    ## 5218     5222    0.9     
    ## 5239     5240    0.3     
    ## 5268     5301    19.4    
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5105     5135    13.4    
    ## 5163     5279    66.1    
    ## 
    ## 
    ## min  max prob
    ## 5326     5402    67.4    
    ## 5446     5470    24  
    ## 5560     5570    3.5     
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    28.8    
    ## 5417     5442    66  
    ## 
    ## 
    ## min  max prob
    ## 5041     5072    17  
    ## 5107     5127    8   
    ## 5167     5277    69.9    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5354    3.7     
    ## 5356     5368    4.6     
    ## 5371     5418    56.2    
    ## 5440     5464    20.2    
    ## 
    ## 
    ## min  max prob
    ## 5314     5328    18.4    
    ## 5389     5392    1.5     
    ## 5400     5447    74.9    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.8    
    ## 5101     5140    17.9    
    ## 5161     5199    19.4    
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 5926     5954    42.6    
    ## 5957     5989    52  
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.7    
    ## 5213     5224    4.3     
    ## 5231     5250    5.5     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5050     5092    18.9    
    ## 5097     5143    22.6    
    ## 5157     5193    19  
    ## 5212     5286    34.5    
    ## 
    ## 
    ## min  max prob
    ## 5587     5608    95  
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.6    
    ## 5102     5140    16.8    
    ## 5161     5203    20  
    ## 5211     5283    41.5    
    ## 
    ## 
    ## min  max prob
    ## 5326     5385    65.5    
    ## 5446     5472    23.7    
    ## 5556     5571    5.7     
    ## 
    ## 
    ## min  max prob
    ## 5749     5829    63.6    
    ## 5845     5849    1.7     
    ## 5852     5897    29.5    
    ## 
    ## 
    ## min  max prob
    ## 5661     5694    16.7    
    ## 5699     5701    0.6     
    ## 5706     5749    64.5    
    ## 5828     5856    13  
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5135    13  
    ## 5164     5279    66.5    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    33.8    
    ## 5117     5185    39.5    
    ## 5217     5222    1   
    ## 5239     5240    0.3     
    ## 5268     5303    20.3    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18.2    
    ## 5160     5199    19.4    
    ## 5211     5284    40  
    ## 
    ## 
    ## min  max prob
    ## 5312     5325    23.8    
    ## 5410     5444    71  
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    24.4    
    ## 5411     5444    70.5    
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    33.8    
    ## 5117     5184    39.6    
    ## 5218     5221    0.7     
    ## 5240     5240    0.1     
    ## 5268     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5331     5374    23.3    
    ## 5458     5483    18.3    
    ## 5520     5520    0.2     
    ## 5528     5579    53  
    ## 
    ## 
    ## min  max prob
    ## 5049     5087    17.2    
    ## 5101     5141    19.4    
    ## 5160     5195    19.2    
    ## 5211     5284    39.1    
    ## 
    ## 
    ## min  max prob
    ## 5066     5111    33.2    
    ## 5121     5169    37.6    
    ## 5173     5180    1.2     
    ## 5273     5303    23  
    ## 
    ## 
    ## min  max prob
    ## 5325     5339    11.6    
    ## 5341     5409    58.2    
    ## 5446     5468    25  
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5393     5398    1.3     
    ## 5446     5472    23.6    
    ## 5555     5571    6.2     
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.7    
    ## 5214     5223    2.6     
    ## 5236     5243    1.8     
    ## 5260     5297    16.7    
    ## 
    ## 
    ## min  max prob
    ## 5046     5086    17  
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 4887     4903    3.7     
    ## 4908     4930    5.3     
    ## 4958     5044    85.9    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.7    
    ## 5214     5223    2.6     
    ## 5236     5243    1.8     
    ## 5260     5297    16.7    
    ## 
    ## 
    ## min  max prob
    ## 5047     5082    16  
    ## 5102     5138    16.1    
    ## 5162     5202    19.8    
    ## 5211     5282    43  
    ## 
    ## 
    ## min  max prob
    ## 4979     5008    6.8     
    ## 5036     5069    19.8    
    ## 5109     5124    4.9     
    ## 5169     5172    0.7     
    ## 5181     5275    62.8    
    ## 
    ## 
    ## min  max prob
    ## 5753     5826    70.3    
    ## 5861     5903    24.5    
    ## 
    ## 
    ## min  max prob
    ## 5319     5331    10.9    
    ## 5376     5425    64.1    
    ## 5431     5457    20  
    ## 
    ## 
    ## min  max prob
    ## 5325     5409    69.9    
    ## 5446     5469    25  
    ## 
    ## 
    ## min  max prob
    ## 5741     5772    19.5    
    ## 5780     5794    4   
    ## 5805     5892    71.4    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5102     5140    17.3    
    ## 5161     5199    19.4    
    ## 5211     5283    41.5    
    ## 
    ## 
    ## min  max prob
    ## 4982     5005    4.2     
    ## 5037     5070    19  
    ## 5108     5124    5.6     
    ## 5168     5173    1.1     
    ## 5178     5276    65  
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    17  
    ## 5101     5140    18  
    ## 5161     5198    19.2    
    ## 5211     5283    40.7    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.3    
    ## 5101     5141    18.5    
    ## 5160     5199    19.4    
    ## 5211     5284    39.8    
    ## 
    ## 
    ## min  max prob
    ## 5084     5102    11.8    
    ## 5139     5160    17.2    
    ## 5283     5314    65.9    
    ## 
    ## 
    ## min  max prob
    ## 5047     5082    16  
    ## 5103     5138    15.8    
    ## 5162     5202    19.8    
    ## 5211     5282    43.4    
    ## 
    ## 
    ## min  max prob
    ## 5052     5145    44.9    
    ## 5155     5190    18.7    
    ## 5213     5288    31.3    
    ## 
    ## 
    ## min  max prob
    ## 5045     5076    15.3    
    ## 5105     5134    12.6    
    ## 5164     5279    66.9    
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.1    
    ## 5122     5168    37.3    
    ## 5275     5304    25.6    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.2    
    ## 4956     5041    72.7    
    ## 
    ## 
    ## min  max prob
    ## 5647     5721    95  
    ## 
    ## 
    ## min  max prob
    ## 5324     5338    11.1    
    ## 5342     5410    59.1    
    ## 5444     5467    24.7    
    ## 
    ## 
    ## min  max prob
    ## 5319     5332    11  
    ## 5375     5424    63.8    
    ## 5432     5460    20.1    
    ## 
    ## 
    ## min  max prob
    ## 5470     5489    20.6    
    ## 5504     5559    59.6    
    ## 5566     5583    14.7    
    ## 
    ## 
    ## min  max prob
    ## 5482     5530    79.8    
    ## 5578     5588    15  
    ## 
    ## 
    ## min  max prob
    ## 4885     4904    6.2     
    ## 4906     4931    8.4     
    ## 4957     5043    80.2    
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.1    
    ## 5155     5189    19  
    ## 5213     5254    14.6    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5312     5326    22.2    
    ## 5408     5446    72.6    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    26.2    
    ## 4956     5040    68.7    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    27.6    
    ## 4955     5040    67.3    
    ## 
    ## 
    ## min  max prob
    ## 5047     5088    17.4    
    ## 5100     5141    18.5    
    ## 5160     5199    19.3    
    ## 5211     5284    39.6    
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5102     5139    16  
    ## 5162     5204    20.2    
    ## 5211     5282    42.3    
    ## 
    ## 
    ## min  max prob
    ## 5061     5113    34.1    
    ## 5118     5184    39.7    
    ## 5219     5221    0.5     
    ## 5270     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    72.8    
    ## 5214     5224    3.1     
    ## 5234     5244    2.6     
    ## 5259     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.3    
    ## 5214     5224    2.9     
    ## 5236     5244    2.1     
    ## 5260     5297    16.6    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18.1    
    ## 5099     5142    21.2    
    ## 5158     5193    19.2    
    ## 5212     5285    36.4    
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    63.2    
    ## 5446     5473    23.1    
    ## 5553     5573    8.6     
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.5     
    ## 
    ## 
    ## min  max prob
    ## 5745     5773    19  
    ## 5777     5796    7.3     
    ## 5803     5892    68.7    
    ## 
    ## 
    ## min  max prob
    ## 4978     5011    11.6    
    ## 5034     5068    20.9    
    ## 5109     5123    3.9     
    ## 5170     5170    0.1     
    ## 5181     5214    33.6    
    ## 5216     5274    24.7    
    ## 
    ## 
    ## min  max prob
    ## 5326     5388    63.8    
    ## 5392     5399    1.9     
    ## 5446     5471    23.7    
    ## 5556     5571    5.5     
    ## 
    ## 
    ## min  max prob
    ## 4967     5049    91.1    
    ## 5200     5212    3.8     
    ## 
    ## 
    ## min  max prob
    ## 5050     5090    18.4    
    ## 5097     5143    22.5    
    ## 5157     5193    19.1    
    ## 5212     5286    34.8    
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.2    
    ## 5158     5195    19.1    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5319     5333    11.1    
    ## 5350     5350    0.2     
    ## 5373     5425    63.1    
    ## 5431     5461    20.6    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74  
    ## 5216     5223    1.6     
    ## 5238     5242    0.9     
    ## 5264     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5088    17.4    
    ## 5100     5141    18.5    
    ## 5160     5199    19.3    
    ## 5211     5284    39.6    
    ## 
    ## 
    ## min  max prob
    ## 5052     5146    45.8    
    ## 5154     5189    18.6    
    ## 5213     5288    30.5    
    ## 
    ## 
    ## min  max prob
    ## 5092     5096    1.2     
    ## 5145     5153    2.6     
    ## 5288     5318    91.1    
    ## 
    ## 
    ## min  max prob
    ## 5046     5081    16  
    ## 5103     5138    15.4    
    ## 5162     5204    20.2    
    ## 5211     5281    43.3    
    ## 
    ## 
    ## min  max prob
    ## 4889     4902    2.1     
    ## 4910     4929    3.2     
    ## 4959     5047    89.7    
    ## 
    ## 
    ## min  max prob
    ## 5657     5726    95  
    ## 
    ## 
    ## min  max prob
    ## 5738     5771    19.8    
    ## 5784     5786    0.5     
    ## 5806     5891    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    16.9    
    ## 5101     5141    17.8    
    ## 5161     5201    19.6    
    ## 5211     5284    40.7    
    ## 
    ## 
    ## min  max prob
    ## 4988     4992    0.6     
    ## 5038     5079    17.5    
    ## 5104     5136    10.7    
    ## 5163     5279    66.2    
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 5064     5113    34.2    
    ## 5119     5169    37.3    
    ## 5171     5183    2.4     
    ## 5219     5221    0.4     
    ## 5271     5302    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    24.4    
    ## 5411     5444    70.5    
    ## 
    ## 
    ## min  max prob
    ## 5066     5112    33.8    
    ## 5119     5169    37.6    
    ## 5172     5182    1.8     
    ## 5220     5220    0.1     
    ## 5272     5303    21.6    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    34.5    
    ## 5117     5185    40  
    ## 5218     5222    0.9     
    ## 5239     5240    0.3     
    ## 5268     5301    19.4    
    ## 
    ## 
    ## min  max prob
    ## 5046     5080    15.8    
    ## 5103     5137    15.1    
    ## 5162     5204    20.2    
    ## 5211     5281    43.8    
    ## 
    ## 
    ## min  max prob
    ## 4888     4902    2.7     
    ## 4909     4930    4.2     
    ## 4958     5045    88  
    ## 
    ## 
    ## min  max prob
    ## 5303     5322    64.6    
    ## 5421     5437    30  
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.6    
    ## 5116     5186    40.1    
    ## 5217     5222    1.2     
    ## 5238     5241    0.7     
    ## 5266     5300    18.3    
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 5046     5077    15.3    
    ## 5105     5135    13.5    
    ## 5164     5279    66.1    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 5474     5494    21.2    
    ## 5496     5549    62.7    
    ## 5573     5584    11  
    ## 
    ## 
    ## min  max prob
    ## 5603     5650    95  
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5102     5140    17.3    
    ## 5161     5199    19.4    
    ## 5211     5283    41.5    
    ## 
    ## 
    ## min  max prob
    ## 5908     5941    92.2    
    ## 5976     5981    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5933     5992    95  
    ## 
    ## 
    ## min  max prob
    ## 5320     5333    10.8    
    ## 5350     5350    0.2     
    ## 5373     5424    64.2    
    ## 5433     5462    19.7    
    ## 
    ## 
    ## min  max prob
    ## 5052     5144    44.3    
    ## 5155     5191    18.8    
    ## 5212     5287    31.7    
    ## 
    ## 
    ## min  max prob
    ## 5587     5603    95  
    ## 
    ## 
    ## min  max prob
    ## 4887     4903    3.7     
    ## 4908     4930    5.3     
    ## 4958     5044    85.9    
    ## 
    ## 
    ## min  max prob
    ## 5327     5383    60.9    
    ## 5447     5473    21.7    
    ## 5551     5573    12.2    
    ## 
    ## 
    ## min  max prob
    ## 5752     5827    69.5    
    ## 5859     5903    25.5    
    ## 
    ## 
    ## min  max prob
    ## 5325     5339    11.4    
    ## 5341     5409    58.5    
    ## 5446     5468    25.1    
    ## 
    ## 
    ## min  max prob
    ## 5051     5093    19.3    
    ## 5096     5144    23.8    
    ## 5156     5191    18.8    
    ## 5212     5287    33  
    ## 
    ## 
    ## min  max prob
    ## 4892     4900    1.2     
    ## 4913     4928    2.3     
    ## 4959     5047    90.7    
    ## 5205     5210    0.7     
    ## 
    ## 
    ## min  max prob
    ## 5316     5328    16.7    
    ## 5388     5393    2.7     
    ## 5397     5447    75.5    
    ## 
    ## 
    ## min  max prob
    ## 5046     5081    16  
    ## 5103     5138    15.4    
    ## 5162     5204    20.2    
    ## 5211     5281    43.4    
    ## 
    ## 
    ## min  max prob
    ## 5055     5186    75.3    
    ## 5216     5223    1.9     
    ## 5237     5242    1.2     
    ## 5263     5297    16.4    
    ## 
    ## 
    ## min  max prob
    ## 4968     5049    90.4    
    ## 5199     5212    4.5     
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    47.9    
    ## 5151     5189    19.5    
    ## 5213     5227    5.6     
    ## 5231     5252    6.8     
    ## 5257     5289    15  
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18  
    ## 5160     5200    19.5    
    ## 5211     5284    40.3    
    ## 
    ## 
    ## min  max prob
    ## 5046     5085    16.8    
    ## 5101     5140    16.9    
    ## 5161     5204    20.2    
    ## 5211     5283    41.2    
    ## 
    ## 
    ## min  max prob
    ## 5752     5827    70.6    
    ## 5859     5900    24.3    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5354    3.7     
    ## 5356     5368    4.6     
    ## 5371     5418    56.2    
    ## 5440     5464    20.2    
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.7    
    ## 5155     5189    19.3    
    ## 5213     5252    13.7    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5474     5548    84.3    
    ## 5574     5584    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5312     5327    21.2    
    ## 5406     5447    73.6    
    ## 
    ## 
    ## min  max prob
    ## 5050     5093    19  
    ## 5096     5144    22.8    
    ## 5157     5193    18.8    
    ## 5212     5286    34.4    
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 5052     5145    44.9    
    ## 5155     5190    18.7    
    ## 5213     5288    31.3    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    17  
    ## 5101     5141    18.1    
    ## 5161     5200    19.4    
    ## 5211     5284    40.4    
    ## 
    ## 
    ## min  max prob
    ## 4970     5049    89.9    
    ## 5200     5212    5   
    ## 
    ## 
    ## min  max prob
    ## 4979     5009    8.2     
    ## 5035     5069    20.3    
    ## 5109     5123    4.4     
    ## 5169     5171    0.5     
    ## 5181     5275    61.6    
    ## 
    ## 
    ## min  max prob
    ## 5327     5383    66.4    
    ## 5447     5471    22.9    
    ## 5557     5571    5.7     
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    66.4    
    ## 5446     5471    24.1    
    ## 5558     5571    4.3     
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.1    
    ## 5214     5224    3.1     
    ## 5235     5244    2.4     
    ## 5259     5296    16.4    
    ## 
    ## 
    ## min  max prob
    ## 4894     4899    0.6     
    ## 4916     4927    1.4     
    ## 4960     5049    90.9    
    ## 5201     5212    2   
    ## 
    ## 
    ## min  max prob
    ## 5067     5110    32.7    
    ## 5122     5168    37.7    
    ## 5275     5304    24.5    
    ## 
    ## 
    ## min  max prob
    ## 5297     5318    95  
    ## 
    ## 
    ## min  max prob
    ## 5316     5327    15  
    ## 5387     5394    4.6     
    ## 5396     5447    75.2    
    ## 
    ## 
    ## min  max prob
    ## 5050     5090    18.2    
    ## 5097     5143    21.9    
    ## 5157     5194    19.1    
    ## 5212     5286    35.6    
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 5046     5086    17  
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 5045     5075    15.1    
    ## 5106     5134    12.6    
    ## 5164     5279    67.2    
    ## 
    ## 
    ## min  max prob
    ## 5756     5823    63.9    
    ## 5879     5911    31  
    ## 
    ## 
    ## min  max prob
    ## 5043     5080    16.4    
    ## 5104     5136    13  
    ## 5163     5280    65.6    
    ## 
    ## 
    ## min  max prob
    ## 5606     5653    95  
    ## 
    ## 
    ## min  max prob
    ## 5326     5402    67.4    
    ## 5446     5470    24  
    ## 5560     5570    3.5     
    ## 
    ## 
    ## min  max prob
    ## 5318     5329    11.3    
    ## 5377     5451    83.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5146    45.9    
    ## 5153     5189    18.9    
    ## 5213     5288    30.2    
    ## 
    ## 
    ## min  max prob
    ## 4965     5049    92  
    ## 5200     5212    3   
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    75.4    
    ## 5215     5223    2.2     
    ## 5237     5242    1.3     
    ## 5263     5296    16  
    ## 
    ## 
    ## min  max prob
    ## 5317     5327    13.4    
    ## 5386     5447    81.1    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.8    
    ## 5101     5140    17.9    
    ## 5161     5199    19.4    
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    16.9    
    ## 5101     5141    17.8    
    ## 5161     5201    19.6    
    ## 5211     5284    40.7    
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18  
    ## 5099     5142    21  
    ## 5158     5194    19.3    
    ## 5212     5285    36.7    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    2.2     
    ## 5359     5366    2.1     
    ## 5372     5420    60.2    
    ## 5437     5464    19.8    
    ## 
    ## 
    ## min  max prob
    ## 5920     5952    51.2    
    ## 5961     5989    43.7    
    ## 
    ## 
    ## min  max prob
    ## 4965     5050    90.5    
    ## 5196     5213    4.4     
    ## 
    ## 
    ## min  max prob
    ## 5326     5387    64.1    
    ## 5394     5396    0.6     
    ## 5446     5472    23.5    
    ## 5555     5572    6.7     
    ## 
    ## 
    ## min  max prob
    ## 5046     5080    15.8    
    ## 5103     5137    15  
    ## 5162     5206    20.6    
    ## 5211     5281    43.6    
    ## 
    ## 
    ## min  max prob
    ## 5476     5546    84.7    
    ## 5576     5585    10  
    ## 
    ## 
    ## min  max prob
    ## 5481     5532    81.4    
    ## 5577     5588    13.6    
    ## 
    ## 
    ## min  max prob
    ## 4962     5049    92.4    
    ## 5200     5212    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5045     5077    15.5    
    ## 5105     5134    13  
    ## 5164     5279    66.6    
    ## 
    ## 
    ## min  max prob
    ## 4880     4936    26.2    
    ## 4956     5040    68.7    
    ## 
    ## 
    ## min  max prob
    ## 5043     5080    16.4    
    ## 5104     5136    13  
    ## 5163     5280    65.6    
    ## 
    ## 
    ## min  max prob
    ## 5052     5146    45.8    
    ## 5154     5189    18.6    
    ## 5213     5288    30.5    
    ## 
    ## 
    ## min  max prob
    ## 5327     5380    60.4    
    ## 5448     5473    20.7    
    ## 5552     5573    13.7    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    41.2    
    ## 
    ## 
    ## min  max prob
    ## 5468     5486    20.2    
    ## 5508     5582    74.7    
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    33.7    
    ## 5117     5184    39.5    
    ## 5218     5221    0.6     
    ## 5240     5240    0.1     
    ## 5269     5303    21  
    ## 
    ## 
    ## min  max prob
    ## 5046     5080    15.8    
    ## 5103     5137    15.1    
    ## 5162     5204    20.2    
    ## 5211     5281    43.8    
    ## 
    ## 
    ## min  max prob
    ## 5603     5650    95  
    ## 
    ## 
    ## min  max prob
    ## 5046     5081    16  
    ## 5103     5138    15.4    
    ## 5162     5204    20.2    
    ## 5211     5281    43.3    
    ## 
    ## 
    ## min  max prob
    ## 5326     5386    64.4    
    ## 5395     5396    0.4     
    ## 5446     5472    23.6    
    ## 5555     5572    6.5     
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.5    
    ## 5198     5212    5.3     
    ## 
    ## 
    ## min  max prob
    ## 4977     5012    13.6    
    ## 5033     5068    21.3    
    ## 5110     5123    3.5     
    ## 5182     5214    33.3    
    ## 5217     5274    23.1    
    ## 
    ## 
    ## min  max prob
    ## 5657     5727    95  
    ## 
    ## 
    ## min  max prob
    ## 5081     5103    14.7    
    ## 5138     5161    20.4    
    ## 5282     5313    59.7    
    ## 
    ## 
    ## min  max prob
    ## 5318     5328    12.3    
    ## 5383     5448    82.4    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    70.1    
    ## 5213     5224    4.2     
    ## 5232     5250    5   
    ## 5257     5292    15.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5149    50.2    
    ## 5151     5188    19.9    
    ## 5213     5224    4.5     
    ## 5232     5249    5.1     
    ## 5257     5289    15.2    
    ## 
    ## 
    ## min  max prob
    ## 5042     5079    16.5    
    ## 5104     5136    12.3    
    ## 5163     5280    66.2    
    ## 
    ## 
    ## min  max prob
    ## 4977     5014    15.5    
    ## 5032     5068    21  
    ## 5109     5123    3.8     
    ## 5170     5170    0.2     
    ## 5181     5274    54.5    
    ## 
    ## 
    ## min  max prob
    ## 4921     4926    0.6     
    ## 4961     5050    90.9    
    ## 5196     5213    3.5     
    ## 
    ## 
    ## min  max prob
    ## 4980     5007    5.9     
    ## 5036     5071    18.4    
    ## 5107     5127    6.8     
    ## 5167     5277    63.9    
    ## 
    ## 
    ## min  max prob
    ## 5297     5319    93.4    
    ## 5428     5430    1.5     
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    71.6    
    ## 5213     5224    3.8     
    ## 5232     5245    3.6     
    ## 5257     5293    15.8    
    ## 
    ## 
    ## min  max prob
    ## 5332     5349    11  
    ## 5351     5371    6.3     
    ## 5462     5483    18.3    
    ## 5529     5579    59.4    
    ## 
    ## 
    ## min  max prob
    ## 5326     5405    68.1    
    ## 5446     5469    24.1    
    ## 5561     5569    2.7     
    ## 
    ## 
    ## min  max prob
    ## 5078     5104    21.1    
    ## 5136     5162    28.6    
    ## 5281     5309    45.1    
    ## 
    ## 
    ## min  max prob
    ## 4969     5049    89.7    
    ## 5199     5212    5.2     
    ## 
    ## 
    ## min  max prob
    ## 5046     5078    15.4    
    ## 5104     5136    14.1    
    ## 5163     5279    65.5    
    ## 
    ## 
    ## min  max prob
    ## 4969     5050    88  
    ## 5196     5213    6.8     
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.7    
    ## 5214     5223    2.6     
    ## 5236     5243    1.8     
    ## 5260     5297    16.7    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.6    
    ## 5347     5353    2.2     
    ## 5359     5366    2.1     
    ## 5372     5420    60.2    
    ## 5437     5464    19.8    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5368    10.8    
    ## 5371     5417    52.5    
    ## 5441     5465    21.5    
    ## 
    ## 
    ## min  max prob
    ## 5060     5113    33.8    
    ## 5117     5184    39.6    
    ## 5218     5221    0.7     
    ## 5240     5240    0.1     
    ## 5268     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5313     5327    19.6    
    ## 5390     5391    0.6     
    ## 5402     5447    74.6    
    ## 
    ## 
    ## min  max prob
    ## 5050     5089    18.2    
    ## 5098     5142    22.1    
    ## 5158     5193    19.4    
    ## 5212     5285    35.3    
    ## 
    ## 
    ## min  max prob
    ## 4977     5014    15.5    
    ## 5032     5068    21  
    ## 5109     5123    3.8     
    ## 5170     5170    0.2     
    ## 5181     5274    54.5    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    33.9    
    ## 5117     5184    39.4    
    ## 5218     5222    0.8     
    ## 5240     5240    0.1     
    ## 5268     5303    20.7    
    ## 
    ## 
    ## min  max prob
    ## 5046     5082    16.1    
    ## 5103     5138    15.3    
    ## 5162     5281    63.4    
    ## 
    ## 
    ## min  max prob
    ## 5611     5634    18.5    
    ## 5639     5664    48.4    
    ## 5672     5714    27.9    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.7    
    ## 5213     5224    4.3     
    ## 5231     5250    5.5     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.5    
    ## 5099     5142    19.5    
    ## 5159     5198    19.3    
    ## 5211     5285    38.6    
    ## 
    ## 
    ## min  max prob
    ## 5045     5076    15.3    
    ## 5105     5134    12.6    
    ## 5164     5279    66.9    
    ## 
    ## 
    ## min  max prob
    ## 5048     5088    17.5    
    ## 5099     5142    19.5    
    ## 5159     5197    19.2    
    ## 5211     5284    38.7    
    ## 
    ## 
    ## min  max prob
    ## 5468     5486    20.2    
    ## 5508     5582    74.7    
    ## 
    ## 
    ## min  max prob
    ## 5607     5654    95  
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5103     5138    15.6    
    ## 5162     5282    63  
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.6    
    ## 5102     5139    16.9    
    ## 5161     5201    19.7    
    ## 5211     5283    41.8    
    ## 
    ## 
    ## min  max prob
    ## 5326     5406    69.2    
    ## 5446     5468    25.6    
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    75.5    
    ## 5216     5222    1.5     
    ## 5238     5242    0.9     
    ## 5265     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5066     5112    33.8    
    ## 5119     5169    37.6    
    ## 5172     5182    1.8     
    ## 5220     5220    0.1     
    ## 5272     5303    21.6    
    ## 
    ## 
    ## min  max prob
    ## 5326     5389    64.4    
    ## 5392     5400    2.2     
    ## 5446     5471    24  
    ## 5558     5570    4.3     
    ## 
    ## 
    ## min  max prob
    ## 5328     5379    55.7    
    ## 5449     5474    19.5    
    ## 5549     5574    19.6    
    ## 
    ## 
    ## min  max prob
    ## 5046     5084    16.6    
    ## 5102     5139    16.4    
    ## 5161     5203    20.1    
    ## 5211     5283    41.8    
    ## 
    ## 
    ## min  max prob
    ## 4962     5049    92.4    
    ## 5200     5212    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 5326     5387    66.2    
    ## 5393     5398    1.2     
    ## 5446     5470    24.8    
    ## 5561     5569    2.6     
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    35.3    
    ## 5117     5185    40.5    
    ## 5218     5222    0.9     
    ## 5240     5240    0.2     
    ## 5268     5299    18.2    
    ## 
    ## 
    ## min  max prob
    ## 5046     5086    17  
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    40.8    
    ## 
    ## 
    ## min  max prob
    ## 4971     5054    78.3    
    ## 5189     5214    15.2    
    ## 5227     5231    0.5     
    ## 5250     5257    0.9     
    ## 
    ## 
    ## min  max prob
    ## 4965     5049    92  
    ## 5200     5212    3   
    ## 
    ## 
    ## min  max prob
    ## 5326     5384    62.3    
    ## 5446     5473    22.6    
    ## 5552     5573    10.1    
    ## 
    ## 
    ## min  max prob
    ## 4883     4933    18.6    
    ## 4957     5042    76.2    
    ## 
    ## 
    ## min  max prob
    ## 5047     5087    17.2    
    ## 5101     5141    18  
    ## 5160     5200    19.5    
    ## 5211     5284    40.3    
    ## 
    ## 
    ## min  max prob
    ## 5078     5104    19.4    
    ## 5137     5162    26  
    ## 5282     5310    49.6    
    ## 
    ## 
    ## min  max prob
    ## 5657     5726    95  
    ## 
    ## 
    ## min  max prob
    ## 5048     5089    17.9    
    ## 5099     5142    20.1    
    ## 5158     5196    19.2    
    ## 5211     5285    37.7    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34  
    ## 5116     5186    39.7    
    ## 5216     5222    1.4     
    ## 5238     5242    0.8     
    ## 5265     5301    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    28.8    
    ## 5417     5442    66  
    ## 
    ## 
    ## min  max prob
    ## 5311     5324    25.4    
    ## 5413     5444    69.5    
    ## 
    ## 
    ## min  max prob
    ## 4965     5049    92  
    ## 5200     5212    3   
    ## 
    ## 
    ## min  max prob
    ## 5049     5087    17.2    
    ## 5101     5141    19.4    
    ## 5160     5195    19.2    
    ## 5211     5284    39.1    
    ## 
    ## 
    ## min  max prob
    ## 5054     5188    73.7    
    ## 5214     5223    2.6     
    ## 5236     5243    1.8     
    ## 5260     5297    16.7    
    ## 
    ## 
    ## min  max prob
    ## 5319     5332    10.9    
    ## 5374     5424    64.1    
    ## 5432     5461    20  
    ## 
    ## 
    ## min  max prob
    ## 5056     5186    74  
    ## 5216     5223    1.6     
    ## 5238     5242    0.9     
    ## 5264     5300    18.5    
    ## 
    ## 
    ## min  max prob
    ## 5657     5723    95  
    ## 
    ## 
    ## min  max prob
    ## 5733     5763    21.2    
    ## 5809     5889    73.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5144    46.7    
    ## 5155     5189    19.3    
    ## 5213     5252    13.7    
    ## 5256     5287    15.1    
    ## 
    ## 
    ## min  max prob
    ## 5049     5089    18.1    
    ## 5099     5142    21.2    
    ## 5158     5193    19.2    
    ## 5212     5285    36.4    
    ## 
    ## 
    ## min  max prob
    ## 5328     5378    56.5    
    ## 5450     5474    18.9    
    ## 5550     5573    19.6    
    ## 
    ## 
    ## min  max prob
    ## 5058     5114    35.3    
    ## 5116     5185    40.5    
    ## 5217     5222    1.2     
    ## 5239     5241    0.5     
    ## 5267     5299    17.5    
    ## 
    ## 
    ## min  max prob
    ## 5603     5650    95  
    ## 
    ## 
    ## min  max prob
    ## 4967     5049    89.5    
    ## 5197     5213    5.3     
    ## 
    ## 
    ## min  max prob
    ## 5047     5086    16.9    
    ## 5101     5141    17.7    
    ## 5161     5202    19.7    
    ## 5211     5284    40.6    
    ## 
    ## 
    ## min  max prob
    ## 5046     5084    16.6    
    ## 5102     5139    16.4    
    ## 5161     5203    20.1    
    ## 5211     5283    41.8    
    ## 
    ## 
    ## min  max prob
    ## 5046     5083    16.3    
    ## 5102     5139    16  
    ## 5162     5204    20.2    
    ## 5211     5282    42.3    
    ## 
    ## 
    ## min  max prob
    ## 5046     5076    15.1    
    ## 5106     5134    13.1    
    ## 5164     5204    19.8    
    ## 5211     5279    46.9    
    ## 
    ## 
    ## min  max prob
    ## 5657     5727    95  
    ## 
    ## 
    ## min  max prob
    ## 5050     5090    18.2    
    ## 5097     5143    21.9    
    ## 5157     5194    19.1    
    ## 5212     5286    35.6    
    ## 
    ## 
    ## min  max prob
    ## 5053     5189    69.7    
    ## 5213     5224    4.3     
    ## 5231     5250    5.5     
    ## 5257     5291    15.4    
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.5    
    ## 5213     5224    3.5     
    ## 5233     5244    3   
    ## 5258     5294    16  
    ## 
    ## 
    ## min  max prob
    ## 5049     5087    17.2    
    ## 5101     5141    19.4    
    ## 5160     5195    19.2    
    ## 5211     5284    39.1    
    ## 
    ## 
    ## min  max prob
    ## 5047     5085    16.7    
    ## 5101     5140    17.1    
    ## 5161     5203    20  
    ## 5211     5283    41.2    
    ## 
    ## 
    ## min  max prob
    ## 4880     4935    25.3    
    ## 4956     5040    69.4    
    ## 
    ## 
    ## min  max prob
    ## 5044     5072    15.2    
    ## 5107     5129    10.1    
    ## 5166     5277    69.5    
    ## 
    ## 
    ## min  max prob
    ## 5474     5548    84.6    
    ## 5574     5584    10.4    
    ## 
    ## 
    ## min  max prob
    ## 5606     5653    95  
    ## 
    ## 
    ## min  max prob
    ## 5326     5404    67.9    
    ## 5446     5470    24.2    
    ## 5561     5569    2.7     
    ## 
    ## 
    ## min  max prob
    ## 5327     5381    60.2    
    ## 5448     5473    20.9    
    ## 5551     5573    13.7    
    ## 
    ## 
    ## min  max prob
    ## 5331     5374    31.2    
    ## 5457     5480    17.5    
    ## 5536     5578    46.1    
    ## 
    ## 
    ## min  max prob
    ## 5048     5082    16  
    ## 5102     5138    17.2    
    ## 5162     5196    19  
    ## 5211     5282    42.8    
    ## 
    ## 
    ## min  max prob
    ## 4895     4895    0.1     
    ## 4918     4927    1.1     
    ## 4960     5049    92.1    
    ## 5202     5212    1.7     
    ## 
    ## 
    ## min  max prob
    ## 5474     5547    84.4    
    ## 5574     5584    10.5    
    ## 
    ## 
    ## min  max prob
    ## 5057     5114    34.6    
    ## 5116     5186    40.1    
    ## 5217     5222    1.2     
    ## 5238     5241    0.7     
    ## 5266     5300    18.3    
    ## 
    ## 
    ## min  max prob
    ## 5059     5114    33.8    
    ## 5117     5185    39.5    
    ## 5217     5222    1   
    ## 5239     5240    0.3     
    ## 5268     5303    20.3    
    ## 
    ## 
    ## min  max prob
    ## 5055     5187    73.8    
    ## 5215     5223    2.2     
    ## 5236     5243    1.7     
    ## 5261     5298    17.1    
    ## 
    ## 
    ## min  max prob
    ## 5043     5073    15.5    
    ## 5106     5131    10.8    
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5761     5809    36.5    
    ## 5884     5917    58.4    
    ## 
    ## 
    ## min  max prob
    ## 4922     4926    0.5     
    ## 4961     5049    92.4    
    ## 5201     5212    2.1     
    ## 
    ## 
    ## min  max prob
    ## 4970     5051    86  
    ## 5194     5213    8.9     
    ## 
    ## 
    ## min  max prob
    ## 4884     4904    6.5     
    ## 4906     4932    8.8     
    ## 4957     5043    79.5    
    ## 
    ## 
    ## min  max prob
    ## 5321     5333    10.5    
    ## 5348     5352    1.2     
    ## 5363     5365    0.6     
    ## 5372     5423    63.5    
    ## 5436     5463    19.1    
    ## 
    ## 
    ## min  max prob
    ## 5321     5333    10.4    
    ## 5348     5353    1.6     
    ## 5360     5366    1.6     
    ## 5372     5421    61.8    
    ## 5436     5463    19.4    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 4965     5050    90.5    
    ## 5196     5213    4.4     
    ## 
    ## 
    ## min  max prob
    ## 4885     4904    5.4     
    ## 4906     4931    7.4     
    ## 4957     5043    82.2    
    ## 
    ## 
    ## min  max prob
    ## 5321     5334    10.5    
    ## 5347     5354    2.6     
    ## 5358     5367    2.8     
    ## 5372     5419    59.3    
    ## 5438     5464    19.8    
    ## 
    ## 
    ## min  max prob
    ## 5331     5373    20.8    
    ## 5459     5484    18.5    
    ## 5518     5521    0.8     
    ## 5527     5579    54.7    
    ## 
    ## 
    ## min  max prob
    ## 5322     5334    10.2    
    ## 5346     5368    10.8    
    ## 5371     5417    52.5    
    ## 5441     5465    21.5    
    ## 
    ## 
    ## min  max prob
    ## 5047     5083    16.2    
    ## 5102     5139    16.4    
    ## 5162     5202    19.8    
    ## 5211     5282    42.6    
    ## 
    ## 
    ## min  max prob
    ## 5477     5538    83.7    
    ## 5576     5587    11  
    ## 
    ## 
    ## min  max prob
    ## 5657     5728    95  
    ## 
    ## 
    ## min  max prob
    ## 5606     5662    93.6    
    ## 5693     5697    1.2     
    ## 
    ## 
    ## min  max prob
    ## 5041     5072    17  
    ## 5107     5127    8   
    ## 5167     5277    69.9    
    ## 
    ## 
    ## min  max prob
    ## 4881     4934    22.9    
    ## 4956     5041    72  
    ## 
    ## 
    ## min  max prob
    ## 5327     5382    61.5    
    ## 5447     5473    21.7    
    ## 5552     5572    11.5    
    ## 
    ## 
    ## min  max prob
    ## 4989     4992    0.5     
    ## 5038     5073    17.8    
    ## 5106     5131    8.3     
    ## 5166     5278    68.4    
    ## 
    ## 
    ## min  max prob
    ## 5048     5087    17.3    
    ## 5100     5141    19.4    
    ## 5160     5196    19.1    
    ## 5211     5284    39  
    ## 
    ## 
    ## min  max prob
    ## 5053     5188    72.6    
    ## 5213     5224    3.8     
    ## 5233     5244    3.2     
    ## 5258     5291    15.3    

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

The first column in the *h**e**a**d* above is the year BP and the second is the density of the relevant calibrated radiocarbon date. There are going to be 1000 of these 2-column matrices in the `c14post` list corresponding to the 1000 dates we reandomly generated.
