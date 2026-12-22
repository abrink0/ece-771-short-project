
using Plots
using LinearAlgebra
using Random
using Distributions

# ----- INPUT -------
# true value of target parameter
x_true = [5, 5]

# sample period 
T = 1
# samples
N = 5
# measurement noise variance
r = 0.01 # random value

# initial position and velocity of platform
p0 = [0, 0]
p_velocity = [2, 0]

# ------- HELPER FUNCTIONS ----------
# position of platform at sample k
p(k) = p0 + p_velocity*T*k

# distance squared from platform at time k to x
d_2(k, x) = (x[1] - p(k)[1])^2 + (x[2] - p(k)[2])^2

# gradient of h(k, x) w.r.t x
grad_h(k, x) = [-1*(x[2] - p(k)[2])/d_2(k, x), (x[1] - p(k)[1])/d_2(k, x)]

# FIM evaluated for position x, with measurements up to k
J(x, k) = 1/r*sum(grad_h(i, x)*grad_h(i, x)' for i in 1:k)

# function which turns x into angles
h(k, x) = atan((x[2] - p(k)[2]), (x[1] - p(k)[1])) 

# noisy measurement
z = [h(k, x_true) + sqrt(r)*randn() for k in 1:N]
println("Noisy measurements: $z")

# 2nd derivatives of h(x)
d2h_by_x1_x1(k, x) = 2*(x - p(k))[1]*(x - p(k))[2]/d_2(k, x)^2
d2h_by_x1_x2(k, x) = ((x - p(k))[2]^2 - (x - p(k))[1]^2)/d_2(k, x)^2
d2h_by_x2_x2(k, x) = -2*(x - p(k))[1]*(x - p(k))[2]/d_2(k, x)^2

# gradient of lambda, up to k measurements
grad_lambda(x, k) = (-1/r)*sum(grad_h(i, x)*(z[i] - h(i, x)) for i in 1:k)

d2lambda_by_x1_x1(k, x) = (-1/r)*(d2h_by_x1_x1(k, x)*(z[k] - h(k, x)) - grad_h(k, x)[1]^2)
d2lambda_by_x1_x2(k, x) = (-1/r)*(d2h_by_x1_x2(k, x)*(z[k] - h(k, x)) - grad_h(k, x)[1]*grad_h(k, x)[2])
d2lambda_by_x2_x2(k, x) = (-1/r)*(d2h_by_x2_x2(k, x)*(z[k] - h(k, x)) - grad_h(k, x)[2]^2)

# hessian of lambda, up to k measurements
hessian(x, k) = sum([d2lambda_by_x1_x1(i, x) d2lambda_by_x1_x2(i, x); d2lambda_by_x1_x2(i, x) d2lambda_by_x2_x2(i, x)] for i in 1:k)

# solve using newton's method
function find_x(n)
    x = [4, 2]
    epsilon = 1e-5
    println("Initial guess: x=$x")
    max_iterations = 20
    for i in 1:max_iterations
        x_new = x - inv(hessian(x, n))*grad_lambda(x, n)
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

function evaulate_fim(x, n)
    fim = J(x, n)
    c = cond(fim)
    println("Fisher Information Matrix for x = $x:")
    println(fim)
    println("Condition number: $c")
    if (c > 1/eps(eltype(fim)))
        println("FIM is not invertible, problem is not observable")
		return false
    else
        println("FIM is invertible, problem is observable.\nInverse of FIM:")
        println(inv(fim))
		return true
    end
end

fitting_error(x, m, n) = sum((h(k, x) - m[k])^2 for k in 1:n)
normalized_estimation_error_squared(x_true, x, n) = (x_true - x)'*J(x, n)*(x_true - x)

x_solved = zeros(2, N)
for i in 1:N
	println("\n\n--------- Measurements up to time $i ---------")
	println("\n=====  FIM with true x value  =====")
	if !evaulate_fim(x_true, i)
		continue
	end

	x_solved[:, i] = find_x(i)
	println("\n=====  FIM with estimated x  =====")
	evaulate_fim(x_solved[:, i], i)

	println("\n=====  Fitting error  ======")
	println("Sum of squares of residuals: $(fitting_error(x_solved, z, i))")

	println("\n=====  Normalized Estimation Error Squared  =====")
	nees = normalized_estimation_error_squared(x_true, x_solved[:, i], i)
	println("NEES: $nees")

	d = Chisq(2)
	tail = 0.05
	g_sq = quantile(d, 1 - tail)
	@show g_sq
	if (nees < g_sq)
		println("Efficiency check passes: errors match covariance from CRLB")
	else
		println("Efficiency check fails! this could happen even in case of efficient estimator with probability $(tail*100)%")
	end
end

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

# plotting
plotlyjs()

scatter([p(k)[1] for k in 1:N], [p(k)[2] for k in 1:N], label="Platform positions", aspect_ratio = :equal)
scatter!([x_true[1]], [x_true[2]], label="True x position")
scatter!([x_solved[1, N]], [x_solved[2, N]], label="Final solved position")
for i in 2:N-1
	plot_covariance!(x_solved[:, i], inv(J(x_solved[:, i], i)), label="Uncertainty ellipse $i", visible="legendonly")
end
plot_covariance!(x_solved[:, N], inv(J(x_solved[:, N], N)), label="Final uncertainty ellipse")