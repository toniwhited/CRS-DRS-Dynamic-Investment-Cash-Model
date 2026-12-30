# Policy plots for the DRS model, with capital integrated out.
#
# The state is (z, k, b), with b = cash/capital. Each plot shows the average of a
# policy over capital, as a function of b and z, using the stationary distribution.
# There are two choices of weights, set by conditional_on_b below:
#    false: the distribution of capital given z. The same weights at every b, so the
#           surface is smooth, but it includes (k, b) pairs that firms rarely visit.
#    true:  the distribution of capital given (b, z). This is the average over firms
#           actually in that state, but it is ragged where the distribution is thin.
#           A (b, z) pair with no mass uses the distribution given z.
#
# Run evaluate_drs with printfiles = 1 first: this reads Outputcomp/statespaces.txt,
# the policies (v, k, b, d .asc), dist.asc and moments.txt.

using DelimitedFiles, Plots

outdir = joinpath(@__DIR__, "Outputcomp")

conditional_on_b = false

# ---- grids: the blocks of numbers in statespaces.txt, in the order they are written ----
function numberblocks(file)
    blocks = Vector{Vector{Float64}}[]
    current = Vector{Float64}[]
    for line in eachline(file)
        vals = tryparse.(Float64, split(line))
        if isempty(vals) || any(isnothing, vals)
            isempty(current) || push!(blocks, current)
            current = Vector{Float64}[]
        else
            push!(current, Float64.(vals))
        end
    end
    isempty(current) || push!(blocks, current)
    return blocks
end

blocks = numberblocks(joinpath(outdir, "statespaces.txt"))
zg, kg, kpg, bg, bpg = [first.(blocks[j]) for j in (1, 3, 4, 5, 6)]   # block 2 is the transition matrix
nz, nk, npk, nb, npb = length.((zg, kg, kpg, bg, bpg))

# ---- depreciation rate, from the parameters printed in moments.txt ----
delta = parse(Float64, split(first(filter(l -> occursin("delta", l), readlines(joinpath(outdir, "moments.txt")))))[end])

# ---- policies on the coarse state grid: rows are (k, b) with b varying fastest ----
readpol(name) = permutedims(reshape(readdlm(joinpath(outdir, name))[:, 3:end], nb, nk, nz), (3, 2, 1))   # (z, k, b)
V, KP, BP, D = readpol.(("v.asc", "k.asc", "b.asc", "d.asc"))

# ---- stationary distribution on the fine grid, same row order ----
mew = permutedims(reshape(readdlm(joinpath(outdir, "dist.asc"))[:, 3:end], npb, npk, nz), (3, 2, 1))     # (z, k, b)

# ---- policies on the fine grid: bilinear in log k and b, as in the simulation ----
function bracket(grid, x)
    j = clamp(searchsortedlast(grid, x), 1, length(grid) - 1)
    return j, clamp((x - grid[j])/(grid[j+1] - grid[j]), 0.0, 1.0)
end
kbr = [bracket(log.(kg), log(k)) for k in kpg]
bbr = [bracket(bg, b) for b in bpg]
function tofine(f)
    g = zeros(nz, npk, npb)
    for ib in 1:npb, ik in 1:npk
        (jk, wk), (jb, wb) = kbr[ik], bbr[ib]
        g[:, ik, ib] = (1-wk)*(1-wb)*f[:, jk, jb] + wk*(1-wb)*f[:, jk+1, jb] +
                       (1-wk)*wb*f[:, jk, jb+1]   + wk*wb*f[:, jk+1, jb+1]
    end
    return g
end
kfine = reshape(kpg, 1, npk, 1)
invest = tofine(KP)./kfine .- (1 - delta)     # investment rate, I/k
cash   = tofine(BP)                           # next period's cash/capital
divid  = tofine(D)./kfine                     # distributions/capital
value  = tofine(V)./kfine                     # value/capital

# ---- integrate out capital ----
massbz = dropdims(sum(mew, dims=2), dims=2)                  # (z, b): mass of each (b, z) pair
kgivenz = dropdims(sum(mew, dims=3), dims=3)                 # (z, k)
kgivenz ./= sum(kgivenz, dims=2)
function integrate(f)
    out = zeros(nz, npb)
    for ib in 1:npb, iz in 1:nz
        if conditional_on_b && massbz[iz, ib] > 1.0e-12
            out[iz, ib] = sum(f[iz, :, ib].*mew[iz, :, ib])/massbz[iz, ib]
        else
            out[iz, ib] = sum(f[iz, :, ib].*kgivenz[iz, :])
        end
    end
    return out
end

println("Share of (b, z) pairs with mass: ", round(count(massbz .> 1.0e-12)/length(massbz), digits=3))

function plotit(f, zlab, ttl, file; cam=(30, 30))
    surface(bpg, zg, integrate(f), xlabel="Cash/Capital", ylabel="z", zlabel=zlab,
            title=ttl, camera=cam, colormap=:viridis)
    savefig(joinpath(outdir, file))
end

plotit(value,  "V(b,z)/k", "Value Function",    "value_function.png")
plotit(cash,   "b'(b,z)",  "Cash Policy",       "cash_policy.png"; cam=(30, 60))
plotit(invest, "i(b,z)",   "Investment Policy", "investment_policy.png")
plotit(divid,  "d(b,z)/k", "Dividend Policy",   "dividend_policy.png")

heatmap(bpg, zg, massbz, xlabel="Cash/Capital", ylabel="z", title="Stationary Distribution of (b, z)", colormap=:viridis)
savefig(joinpath(outdir, "dist_bz.png"))

println("Plots saved to $outdir")
