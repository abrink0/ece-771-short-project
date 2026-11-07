# Description

Small project #1 for ECE 771, from project 3.8.3 in textbook

User inputs:
True value of target parameter x
Sampling period T
Number of samples n
Measurement noise variance r
platform motion:
 - initial position and velocity
 - maneuvers: velocities in each coordinate from time k1*T to k2*T
Initial estimate of x

Additional assumptions:
Motion in a plane (2D)
Unsure if target parameter is moving: I'll assume it is not for the present but should try to leave that open for the future


Functions:
Evaluate FIM for x = true value, indicate if it is invertible and display if so

Calculate position uncertainty for each sampling time


TODO:
clean up code
recalculate FIM for each sampling time
recalculate FIM for estimated parameter
Fitting error
normalized estimation error squared
user input and output