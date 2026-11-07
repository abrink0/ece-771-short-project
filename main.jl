
using Plots
using LinearAlgebra
using Random

# true value of target parameter
x_true = [5, 5]


# sample period 
T = 1
# samples
n = 5
# measurement noise variance
r = 0.01 # random value

#initial position and velocity of platform
p0 = [0, 0]
p_velocity = [2, 0]

# position of platform at sample k
p(k) = p0 + p_velocity*T*k

# distance squared from platform at time k to x
d_2(k, x) = (x[1] - p(k)[1])^2 + (x[2] - p(k)[2])^2

# gradient of h(k, x) w.r.t x
grad_h(k, x) = [-1*(x[2] - p(k)[2])/d_2(k, x), (x[1] - p(k)[1])/d_2(k, x)]

# FIM evaluated for position x
J(x) = 1/r*sum(grad_h(k, x)*grad_h(k, x)' for k in 1:n)

# function which turns x into angle
h(k, x) = atan((x[2] - p(k)[2]), (x[1] - p(k)[1])) 

# noisy measurement
z = [h(k, x_true) + sqrt(r)*randn() for k in 1:n]
println("Noisy measurements: $z")

# 2nd derivatives of h(x)
d2h_by_x1_x1(k, x) = 2*(x - p(k))[1]*(x - p(k))[2]/d_2(k, x)^2
d2h_by_x1_x2(k, x) = ((x - p(k))[2]^2 - (x - p(k))[1]^2)/d_2(k, x)^2
d2h_by_x2_x2(k, x) = -2*(x - p(k))[1]*(x - p(k))[2]/d_2(k, x)^2

# gradient of lambda
grad_lambda(x) = (-1/r)*sum(grad_h(k, x)*(z[k] - h(k, x)) for k in 1:n)

d2lambda_by_x1_x1(k, x) = (-1/r)*(d2h_by_x1_x1(k, x)*(z[k] - h(k, x)) - grad_h(k, x)[1]^2)
d2lambda_by_x1_x2(k, x) = (-1/r)*(d2h_by_x1_x2(k, x)*(z[k] - h(k, x)) - grad_h(k, x)[1]*grad_h(k, x)[2])
d2lambda_by_x2_x2(k, x) = (-1/r)*(d2h_by_x2_x2(k, x)*(z[k] - h(k, x)) - grad_h(k, x)[2]^2)

hessian(x) = sum([d2lambda_by_x1_x1(k, x) d2lambda_by_x1_x2(k, x); d2lambda_by_x1_x2(k, x) d2lambda_by_x2_x2(k, x)] for k in 1:n)

# solve using newton's method
function find_x()
    x = [4, 2]
    epsilon = 1e-5
    println("Initial guess: x=$x")
    max_iterations = 20
    for i in 1:max_iterations
        x_new = x - inv(hessian(x))*grad_lambda(x)
        println("Iteration $i: x=$x_new")
        if (norm(x_new - x) < epsilon)
            println("Terminating: difference = ", norm(x_new - x))
            return x_new
        end
        x = x_new
    end
    println("Max iterations reached without reaching target precision")
    return x
end

x_solved = find_x()

println("Fisher Information Matrix:")
println(J(x_true))
println("Condition number:")
println(cond(J(x_true)))
println("Inverse of FIM:")
println(inv(J(x_true)))

# from gemini
function plot_covariance!(center, Σ; scale=2.4477, kwargs...) # scale=2.4477 is ~95%
    L = cholesky(Σ).L
    t = range(0, 2π, length=100)
    
    # Unit circle points
    circle = [cos.(t)'; sin.(t)']
    
    # Transform: Center + scale * L * UnitCircle
    ellipse = center .+ (scale .* (L * circle))
    
    plot!(ellipse[1, :], ellipse[2, :]; kwargs...)
end


# plot points
scatter([p(k)[1] for k in 1:n], [p(k)[2] for k in 1:n], label="platform positions", aspect_ratio = :equal)
scatter!([x_true[1]], [x_true[2]], label="true x position")
scatter!([x_solved[1]], [x_solved[2]], label="solved position")
plot_covariance!(x_true, inv(J(x_true)))