# FluxSeparator (development version)

# FluxSeparator 2.1.0
* Changed name from `read_CH4_data` to `read_DIY_data` to clearly state that the function is used for DIY sensors.
* Fixed the RH column in the `read_DIY_data` when using different versions of sensor code uses either 'RH%' or 'RH'. These will all be included as 'RH'.
* In the `diffusive_flux` function it will be possible to include the nested data used for the linear model. To do this call _keep_lm_data_ = TRUE.
* Now _station_, _PumpCycle_ or _tempC_ is not mandatory columns needed for the `diffusive_flux` and `ebullitive_flux` functions. If they are not supplied, the functions will set it to 1 and remove it at the end of the function.
* Improved the plot outputs of `diffusive_flux` function to better indicate what points are used for the linear model, and what data is removed due to _remove_observations_prior_ call.

# FluxSeparator 2.0.2
* Diffusive and ebullitive flux function output is not grouped anymore
* DIY_sensor_data now has the correct number of rows. Thanks @Noah Ochoa

# FluxSeparator 2.0.1
* Minor update to citations

# FluxSeparator 2.0.0
* Included a shiny app `FluxSeparatorApp()`
  * The app helps visualize the process of determining diffusive and ebullitive fluxes
  * Allows the user to mark areas of diffusive fluxes by dragging the mouse. 
  * Can be used with DIY sensors or common datatypes like .csv and .data. 

# FluxSeparator 1.0.1

* Moved all dependencies from `Depends` to `Imports` for CRAN compliance.
* Replaced broad `@import` directives with specific `@importFrom` statements.
* Fixed interactive plotting to properly save/restore graphical parameters.
* Removed `setwd()` usage in `diffusive_flux()`.
* Improved documentation and examples across all exported functions.
* Added unit tests with `testthat`.

# FluxSeparator 1.0.0

* Initial release.
* Core functions: `ebullitive_flux()`, `diffusive_flux()`, `ppm_to_umol()`,
  `read_CH4_files()`.
* Included `DIY_sensor_data` example dataset from Lake Lyng.
