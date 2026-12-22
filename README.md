## Before running

1. Extract the project and any MATLAB patches. Set the MATLAB **Current Folder** to `SEFD_scenarios`. Confirm that `run_report_scenarios.m` and `london_grid.mat` are visible in that folder.
2. For the ODE experiments, base MATLAB is sufficient. For all stochastic methods, install **Statistics and Machine Learning Toolbox**. The binomial solver calls `binornd`.
3. Parallel runs require **Parallel Computing Toolbox**. The code can run without it, but stochastic trials then run serially.
4. Check your toolbox licenses and available parallel profile in MATLAB.

   ```matlab
   ver
   license('test','Distrib_Computing_Toolbox')
   license('test','Statistics_Toolbox')
   parallel.defaultClusterProfile
   ```

   In the `ver` output, look for *Parallel Computing Toolbox* and *Statistics and Machine Learning Toolbox*. The license checks should return `1` when the toolbox license is available. If `license('test','Distrib_Computing_Toolbox')` returns `0`, stochastic runs will use one worker.

5. Check how many workers MATLAB can start with the current local profile.

   ```matlab
   c = parcluster('Processes');
   c.NumWorkers
   ```

   You can also check a running pool.

   ```matlab
   pool = gcp('nocreate');
   if isempty(pool)
       disp('No parallel pool is running')
   else
       pool.NumWorkers
   end
   ```

   If the profile reports fewer workers than you expect, open **Home > Parallel > Create and Manage Clusters** and check the `Processes` profile and its worker limit. Your machine's resources and site license may also limit the number available.

## Worker and trial settings

The ensemble uses at most six workers. In `run_report_scenarios.m`, find:

```matlab
p.ensemble_workers = 6;
```

Set the value to a positive whole number no larger than the worker count available from `c.NumWorkers`. The code also caps workers at the number of requested trials, so asking for one trial runs serially. For example, set `p.ensemble_workers = 4` to use up to four workers.

The third argument of `run_report_scenarios` sets the number of retained stochastic trials per method and scenario. This argument does not set the worker count.

```matlab
run_report_scenarios('baseline', 'all', 1)   % one retained trial, useful for a setup check
run_report_scenarios('baseline', 'all', 12)  % twelve retained trials
```

The code may attempt additional trials when a run fades out or is invalid. `p.max_attempts` sets the cap for these attempts. Its default is `max(100,5*runs)`.




# Running the base compare locations
(This is a very baseline implementation of the code, the experiments are more accurate and efficient)
To run the `compare_locations` matlab file, modifying the parameters in the homonymous `parameters` matlab file. Plotting and running should be done automatically, however to avoid unexpectedly long runtimes, please pay attention to the `p.runs` parameter.

# Running the SEFD experiments
## Run all experiments

Run one of these commands in the MATLAB Command Window.

```matlab
report = run_report_scenarios('all', 'ode');      % ODE only
report = run_report_scenarios('all', 'all', 1);   % ODE and all stochastic methods
```

The last argument is the target number of retained trials per stochastic method and scenario. Start with 1 to check the setup, then increase it for the full comparison.

## Run an individual experiment

```matlab
report = run_report_scenarios('baseline',    'all', 1);
report = run_report_scenarios('river',       'all', 1);
report = run_report_scenarios('removal',     'all', 1);
report = run_report_scenarios('sensitivity', 'all', 1);  % Diffusion and reproduction
report = run_report_scenarios('validation',  'ode');
```

Use `'ode'` as the second argument for an ODE-only run. To compare selected stochastic methods with the ODE, pass a cell array such as `{'poisson', 'binomial'}`. The available stochastic methods are `gillespie`, `poisson`, `binomial` and `sde`.

MATLAB prints the output folder under `results/` when the run finishes.
