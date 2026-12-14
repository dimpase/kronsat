# Julia, OSCAR (using its Nemo backend).
# Put this in a fresh directory. Run with
#   julia --project=. -e 'using Pkg; Pkg.add("Oscar")'
#   julia --project=. check_face72_schur.jl
using Oscar

function check_face72()
    lambda = [17,15,13,11,9,7]
    beta = [19,15,13,11,9,5] # conjugate of mu
    B = [7,5,4,3,2,0]
    w = [-2,-4,-8,-10]
    R, x = polynomial_ring(ZZ, ["v1","v2","v3","v4","v5","v6","y1","y2","y3","y4"])
    v, y = x[1:6], x[7:10]
    # s_{lambda'}(v_i*y_j) has s_beta(v)-coefficient (s_lambda * s_mu)(y).
    # Sort the 24 products by decreasing weight. In either alternant, only
    # permutations inside ties maximize weight (rearrangement inequality).
    items = [(B[i]+w[j], v[i]*y[j]) for i in 1:6 for j in 1:4]
    sort!(items; by=first, rev=true)
    wt, z = first.(items), last.(items)
    shape = [count(t -> t >= i, lambda) for i in eachindex(items)] # lambda'
    P = one(R)
    for t in unique(wt)
        I = findall(==(t), wt)
        # Within a tie, the leading Schur factor uses just this slice of the diagram.
        rows = filter(>(0), shape[I])
        if !isempty(rows)
            P *= evaluate(schur_polynomial(partition(rows), length(I)), z[I])
        end
    end
    # Every nonconstant term of the normalized Vandermonde lowers B-weight.
    # The upper bound is attained iff the indicated coefficient is nonzero.
    bound = sum(wt .* shape) - sum(B .* beta)
    H = coeff(P, collect(1:6), beta)
    @assert bound == -276 && !iszero(H)
    @assert H == y[1]^32*y[2]^25*y[3]^7*y[4]^2 *
                 (y[2]*y[4]^2+y[3]^3)*(y[1]^2*y[3]+y[2]^3)
    # Strict decrease of w gives the same coefficients in the Schur basis.
    p, q, u = [32,29,7,4], [34,25,11,2], [33,27,9,3]
    @assert p + q == 2*u
    for (a, expected) in [(p,1),(q,1),(u,0),([34,26,8,4],1),([32,28,10,2],1)]
        @assert sum(w .* a) == bound
        @assert coeff(H, vcat(zeros(Int,6), a)) == expected
    end
    return bound, H
end

println(check_face72())
