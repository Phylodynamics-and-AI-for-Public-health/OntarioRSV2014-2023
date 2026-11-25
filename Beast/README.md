NOTE: The results from the XML files are not included due to filesize limitations on GitHub. The XMLs, however, are setup to perform the same runs that were done for the manuscript.

To perform the prior sampling analyses, you'll need to conver the mcmcmc chains into a simple mcmc and set "sampleFromPrior='true'". The run id for the xml command should look like the following:

```xml
<run id="mcmc" spec="MCMC" chainLength="60000000" sampleFromPrior="true"> 
```

You will know that this has been done correctly if the analysis takes less than 1 minute/million to perform.
