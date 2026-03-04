These files contain the codes used for the following article:
Mesocorticostriatal reinforcement learning of state representation and value with implications for the mechanisms of schizophrenia
Kenji Morita & Arvind Kumar
Journal of Neuroscience 3 March 2026, e1762252026
https://doi.org/10.1523/JNEUROSCI.1762-25.2026

The files titled makeFig#.m are for conducting simulations for the corresponding figures and drawing the figures.

In makeFig#.m files, the following files are used:
   OVRNNRB1.m : code for the OVRNN-RB model
   OVRNNRB1SDfixed.m : variant model with striatum->dopamine weights fixed
   OVRNNRB1s2d2fixed.m : variant model with a simplified configuration
   OVRNNRB1mani.m : model with manipulations
   OVRNNRB1probrew.m : code for probabilistic reward task
   OVRNNRB1SDplamani.m : model with changes in BG/DA plasticity and manipulations
   OVRNNRB1wdev.m : code for examining the development of the weights
   OVRNNRB1c.m : code for the OVRNN-RB model; cosine-similarity is also examined
   FRRB1.m : model with fixed state representation
   meansemNaNomit.m : code for calculating the mean and SEM of matrix with NaN ignored
   setrandoms.m : code for setting pseudo-random numbers

The movies were made by using the following file:
   OVRNNRBdemo.m
