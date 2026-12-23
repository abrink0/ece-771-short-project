# Description

Small project #1 for ECE 771, from project 3.8.3 in textbook

See `main.jl` for the code and `report.pdf` for the detailed description.  

User inputs:
 - True value of target parameter x
 - Sampling period T
 - Number of samples n
 - Measurement noise variance r
 - platform motion:
   - initial position and velocity
   - maneuvers: velocities in each coordinate from time k1*T to k2*T
 - Initial estimate of x

Additional assumptions:
 - Motion in a plane (2D)
 - Assume target parameter is stationary (although code should be easily updatable to allow for it to move)

Functions:
Evaluate FIM for x = true value, indicate if it is invertible and display if so  

Calculate position uncertainty for each sampling time.  
