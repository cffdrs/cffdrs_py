# Prometheus FBP test cases

These 108 cases provide reference inputs and outputs for testing the Python
Fire Behaviour Prediction calculations. The cases were run in Prometheus,
and the results were recorded manually.

The cases cover three weather scenarios across the FBP fuel types, including
D-2 and C-7 with grass curing at 45%, 65%, 85%, and 100%. They also vary slope,
location, fuel composition, and other fuel parameters.

| File | Contents |
| --- | --- |
| `inputs.csv` | Fuel type, weather, terrain, location, fuel parameters, and elapsed time |
| `equilibrium_outputs.csv` | Expected outputs at equilibrium, including spread rate, fire intensity, and fuel consumption |
| `acceleration_outputs.csv` | Expected spread rates, distances, and length-to-breadth ratio at the specified elapsed time |

Corresponding records in the CSV files use the same `id`. The `t` input is
elapsed time in minutes.
