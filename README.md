# Faraday Isolator

MATLAB code for the physics of a Faraday optical isolator. It replaces the Mathematica notebook in a 2001 report by David H. McIntyre, "Faraday Optical Isolators."

Full explanation: [Faraday Isolators](https://ohmdsp.github.io/faraday-isolators/).

| File | Purpose | Needs |
| --- | --- | --- |
| `faraday_symbolic.m` | Finds the indices and polarization states, and checks them | Symbolic Math Toolbox |
| `isolator_demo.m` | Calculates and plots the isolation | Base MATLAB or Octave |
| `isolator_leakage.m` | Leakage and polarization path for one beam angle | Base MATLAB or Octave |

## Where the leakage formula comes from

At a small angle `th` to the field, the crystal has a linear birefringence of about `dn*th^2`. On the Poincaré sphere this tilts the rotation axis by

    psi = (2*pi/lambda)*dn*th^2*d / (pi/2)

where `d` is the thickness for 45 degrees. After a quarter turn, the state misses its target by the angle `psi`, so the leakage is `sin(psi/2)^2`, or about `psi^2/4`. This is `beta*th^4`, with `beta = (n1*dn/gB)^2/4`.

Angles are measured inside the crystal. The polarizers are assumed to be perfect.
