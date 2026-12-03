# C++ flight dynamics model review

This report combines the manual review and the nine CodeRabbit findings. The tables preserve the original findings and proposed fixes. The follow-up records the current status.

## Follow-up verification

A clean CMake build passed. A temporary check linked against the built library verified the four updated behaviors.

| Finding | Current status |
| --- | --- |
| **Specific gas constant** | Fixed. The atmosphere now gives about 1.225 kg/m³ density and 340.3 m/s sound speed at its modeled sea level. [Gas constants](include/constants.hpp#L65-L67) |
| **Body force rotation** | Fixed. With a positive 90° ECEF-to-body rotation about Z, the check produced negative ECEF-Y acceleration from positive body-X thrust. [Velocity derivative](src/dynamics_6DOF_ECEF.cpp#L151-L152) |
| **Negative drag** | Fixed for the nonnegativity finding. A sweep from −180° to 180° in 1° increments passed. The absolute value still introduces a sharp zero-drag minimum near −3.8°, so the calibration recommendation below remains relevant. [Drag coefficient](src/aero_template.cpp#L11-L18) |
| **Ambient pressure in thrust** | Fixed for the pressure sign and zero-throttle findings. The check verified zero thrust and mass flow at zero throttle, and lower thrust at sea level than in vacuum at full throttle. With the example's throttle of 0.002, the clamp now yields zero thrust while mass flow remains 3.2 kg/s. Verify that this behavior matches the intended low-throttle model. [Propulsion model](src/prop_template.cpp#L12-L22), [example throttle](solve_ode.cpp#L38-L39) |

The Euler update direction, final sample time, and 11 km pressure discontinuity are still open. The quaternion, altitude datum, and gravity reference conventions still need confirmation.

## Trajectory and model correctness

| Issue | Effect | Suggested fix and check |
| --- | --- | --- |
| **Euler update sign** | The solver subtracts the derivative while advancing time. Position initially moves against the velocity and mass increases during propellant consumption. [Solver update](solve_ode.cpp#L97-L102) | Use `x_next = x + h * dxdt` and evaluate the derivative at the current sample time before advancing it. Check the first step with constant velocity and a prescribed negative mass derivative. |
| **Final sample time** | The solver stores 100 states and takes 99 steps of 0.6 s, so it ends at 59.4 s. [Solver grid](solve_ode.cpp#L82-L95) | For 100 stored states, use `h = (tf - t0) / (N - 1)`. If the intent is 100 integration steps, store 101 states. Check that the final sample represents 60 s. |
| **Body force rotation** | `R_EB` maps ECEF vectors to body axes. Applying it to body-frame forces rotates them in the wrong direction. [Frame conventions and acceleration](src/dynamics_6DOF_ECEF.cpp#L27-L42), [velocity derivative](src/dynamics_6DOF_ECEF.cpp#L151-L152) | Use `R_EB.transpose()` for the force term. With `R_EB` set to a positive 90° rotation about Z and other accelerations disabled, a positive body-X force should produce negative ECEF-Y acceleration. |
| **Specific gas constant** | `R_sp = R_gas * M` evaluates to about 0.241 J/(kg·K). At fixed pressure and temperature, it makes density about 1,200 times too high and sound speed about 35 times too low. It also affects the pressure profile itself. [Gas constants](include/constants.hpp#L61-L67), [atmosphere](src/atmo_template.cpp#L21-L32) | Divide by molar mass using `R_sp = R_gas / M`. Check for about 287 J/(kg·K), 1.225 kg/m³ sea-level density, and 340 m/s sound speed at the model's sea-level temperature. |
| **Pressure discontinuity at 11 km** | The lower layer uses `g0 / (R_sp * L)`, while the upper layer computes its base pressure with `(g0 / R_sp) * L`. Pressure and density jump at the boundary. [Layer equations](src/atmo_template.cpp#L21-L28) | Share the lower-layer exponent when computing `p11`. After correcting `R_sp`, check pressure and density just below and above 11 km. The boundary pressure should be about 22.6 kPa. [NASA standard-atmosphere table](https://ntrs.nasa.gov/api/citations/20050207438/downloads/20050207438.pdf?attachment=true#page=39) |
| **Ambient pressure in thrust** | The model adds ambient pressure to vacuum thrust. This also gives positive thrust at zero throttle with zero mass flow. [Propulsion model](src/prop_template.cpp#L11-L23) | Subtract `p_atm * vehicle.Ae` inside the existing thrust clamp. Check zero throttle, vacuum, and decreasing thrust with increasing ambient pressure at fixed throttle. [NASA Glenn thrust equation](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/rocket-thrust/) |
| **Negative drag** | The linear drag coefficient becomes negative below about −3.8° angle of attack. The resulting drag component accelerates the vehicle along its air-relative velocity. [Aerodynamic coefficient model](src/aero_template.cpp#L10-L19), [force calculation](src/dynamics_6DOF_ECEF.cpp#L77-L91) | Use a calibrated nonnegative drag law. A quadratic in angle of attack is one option for the small-angle template. Sweep the supported angles and verify that the drag force has a nonpositive dot product with air-relative velocity. |

## Reference conventions

| Issue | Effect | Suggested fix and check |
| --- | --- | --- |
| **Initial quaternion order** | The state and CSV use `qx,qy,qz,qw`. The initial quaternion `[1,0,0,0]` represents a 180° rotation about X in both programs. [Solver initialization](solve_ode.cpp#L25-L29), [dynamics example initialization](compute_dynamics.cpp#L23-L27), [CSV header](solve_ode.cpp#L78) | If the intended initial attitude is identity, use `[0,0,0,1]` in both examples. If the half-turn is intentional, document it. Check the initial rotation matrix against the intended mapping. |
| **Mean Earth radius** | The value labeled mean radius exceeds the arithmetic mean `(2*aE + bE)/3` of the declared WGS‑84 semiaxes by about 4.24 km. [Earth constants](include/constants.hpp#L32-L38) | Derive the mean from the semiaxes if that is the intended quantity. If the current value is a reference radius for a particular model, document its source and purpose. Check each caller's radius convention before changing the shared constant. |
| **Altitude datum** | Both examples initialize the equatorial position using `rE + 1 km`, and the atmosphere computes spherical altitude as `norm(r_ECEF) - rE`. The resulting starting point is roughly 1.9 km below the declared reference ellipsoid at the equator. [Solver initial position](solve_ode.cpp#L15-L20), [dynamics example initial position](compute_dynamics.cpp#L13-L18), [altitude calculation](src/atmo_template.cpp#L18) | Use one altitude datum for initialization and the atmosphere. For WGS‑84 ellipsoidal height, initialize from geodetic coordinates and derive ellipsoidal height from ECEF before any conversion required by the atmospheric model. Check equivalent initial heights at the equator and at a high latitude. |
| **Gravity coefficient provenance** | CodeRabbit flagged the signs and magnitudes of `J3` and `J4`. The gravity equations also use the shared spherical radius for their harmonic reference radius. [Zonal constants](include/constants.hpp#L44-L47), [gravity equations](src/gravity_J4_ECEF.cpp#L16-L42) | Select a documented gravity model and use its gravitational parameter, reference radius, and consistently converted zonal coefficients. Confirm the sign and normalization convention before replacing the literals. Compare acceleration at the equator and at northern and southern latitudes against the chosen reference. |

## Fidelity after the correctness fixes

- **Aerodynamics.** The template ignores Mach and uses linear lift and side-force coefficients. Document the range where this approximation is intended and use calibrated coefficient data if the simulated conditions span a broader range. [Aerodynamics](src/aero_template.cpp#L5-L19)
- **Wind.** Zero ECEF wind is a reasonable calm-air baseline. Use a separate wind model for cases that require atmospheric motion. [Wind model](src/wind_template.cpp#L5-L8)
- **Integration accuracy.** Once the update direction, time grid, and force mapping are corrected, run the same case with successively smaller time steps. Compare position, velocity, attitude, and mass at common times before using the trajectory to evaluate model fidelity. [Solver loop](solve_ode.cpp#L82-L102)
