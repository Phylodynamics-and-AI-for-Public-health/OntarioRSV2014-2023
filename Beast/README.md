# Phylodynamics ReadMe

**NOTE**: The results from the XML files are not included due to filesize limitations on GitHub. The XMLs, however, are setup to perform the same runs that were done for the manuscript.

There are two sets of XML files, one which was used for the Ne calculations (\*Skygrid.xml) and another which was used for Rt (\*BDMMPrime.xml). The former will need to be run with [BEASTX v10.5.0](https://beast.community/) while the latter will need [Beast2 v2.7](https://www.beast2.org/) with the [CoupledMCMC v1.2.2](https://doi.org/10.7717/peerj.9473) and [BDMM-Prime v2.6.3](https://doi.org/10.1093/molbev/msaf130) packages.

To perform the prior sampling analyses, you'll need to convert the `mcmcmc` chains into a simple `mcmc` and set "sampleFromPrior='true'". The run ID on line 136 of the [RSV-A BDMM](./XMLs/RSVA-BDMMPrimeWith2021_BetaSamp_LognormalClock.xml) should look like the following:

```xml
<run id="mcmc" spec="MCMC" chainLength="60000000" sampleFromPrior="true"> 
```

You will know that this has been done correctly if the analysis takes < 1 minute/million to perform.
