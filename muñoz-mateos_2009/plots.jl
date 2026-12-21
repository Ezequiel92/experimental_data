### A Pluto.jl notebook ###
# v1.1.1

#> [frontmatter]

using Markdown
using InteractiveUtils

# ╔═╡ 8bd4f390-591f-11ec-0b66-6585ca602deb
using CairoMakie, DataFrames, FITSIO, JLD2, LaTeXStrings, Statistics, Survival

# ╔═╡ bc031ef8-6fa2-4feb-a354-000960395686
md"""
# Muñoz-Mateos et al. (2009)

### [Muñoz-Mateos et al. (2009)](https://doi.org/10.1088/0004-637X/701/2/1965)
### [Draine & Li (2007)](https://doi.org/10.1086/511055)
### [Draine et al. (2007)](https://doi.org/10.1086/518306)
### [Feigelson et al. (1985)](https://doi.org/10.1086/163225)
### [De Vis et al. (2019)](https://doi.org/10.1051/0004-6361/201834444)
### [Kobulnicky et al. (2004)](https://doi.org/10.1086/425299)
"""

# ╔═╡ 57f02e06-8c3c-4f3b-9d74-a15f3ade8d30
md"""
## Data

### [CDS catalogue J/ApJ/701/1965](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/701/1965)
### [Muñoz-Mateos et al. (2009) tables 1 and 4](https://cdsarc.cds.unistra.fr/ftp/J/ApJ/701/1965/)
"""

# ╔═╡ f4654a59-9bd9-4e28-a12b-e9c3944312f5
md"""
## Read the raw data

[Muñoz-Mateos et al. (2009)](https://doi.org/10.1088/0004-637X/701/2/1965) derive radial profiles of the dust properties of 57 galaxies of the SINGS sample, using the dust models of [Draine & Li (2007)](https://doi.org/10.1086/511055). 

The dust-to-gas ratio is given only for the 21 galaxies with THINGS HI maps, and the ratio is defined as ${M}_\text{dust} / M_\text{gas}$ with ${M}_\text{gas} = 1.36 \, (M_\text{HI} + M_\text{H2})$. The H2 comes from published CO profiles, converted with a metallicity-dependent CO-to-H2 factor. When no CO data exist, ${M}_\text{gas} = 1.36 \, M_\text{HI}$ and the value is flagged, the gas mass is then underestimated, so the ratio is an upper limit.

Without sub-millimetre data, dust colder than about 15 K is not constrained by the fit, so the dust masses can be off by up to ~50%.

The dust mass surface density has no non-detections, as the Table 4 only lists annuli where the SED could be fitted. Beyond the last annulus of a galaxy there is no value, and no limit either.

The dust-to-gas ratio has upper limits in the galaxies without CO data. Their gas mass includes only the atomic gas, so it is smaller than the true gas mass, and the ratio is larger than the true one. We treat these values as upper limits at every radius as a conservative approximation.

**Data issues**

  - `Blank fields`: In the FITS files a blank field is read as 0. The only blank fields we use are the dust-to-gas ratio and its errors for galaxies without HI maps, so a ratio of 0 with both errors 0 is set to NaN (no measurement). A real ratio of exactly 0 (equal dust and gas masses) is impossible.
  - `Missing errors`: NGC 5055 at 672″ has $\log_{10}(\Sigma_\text{dust})$ = 11.70 and $\log_{10}(L_\text{dust})$ = 15.40, with errors equal to the values themselves. This is not a measurement (the next largest value in the table is about 6.4), so rows whose upper error equals the value are dropped.
  - `Missing annuli`: NGC 2403 has no rows at 720″ and 768″. They are added as "no measurement", so the profile is not interpolated across them. (NGC 5055 also has no row at 624″, but once its placeholder row at 672″ is dropped its profile simply ends at 576″.)
  - `Missing profile`: Holmberg I is in Table 1 but has no profiles in Table 4.

**Units** 

$\log_{10}(\Sigma_\text{dust} / \text{M}_\odot \, \text{kpc}^{-2})$
$\log_{10}(M_\text{dust} / M_\text{gas})$
"""

# ╔═╡ d4d9249a-44a3-40b6-8320-5995ea38144c
md"""
### Table 1: global properties
"""

# ╔═╡ 42a1f4cb-c069-4509-b8a8-d86084d34a8c
begin
	#################################################################################
	# Table 1 - Sample (one row per galaxy). Columns used here:
	#
	#     Name      Galaxy name, e.g. "NGC 0628"
	#     2a        Apparent major isophotal diameter D25 [arcmin]
	#     TType     Morphological type T (RC3)
	#################################################################################

	# FITSIO returns Float32: convert to Float64 and round to 6 significant digits
	# (the tables have at most 5)
	to_f64(x) = round.(Float64.(x); sigdigits=6)

	table_1 = let f = FITS("./data/J_ApJ_701_1965_table1.dat.fits")
		hdu = f[2]
		df  = DataFrame(
			name  = String.(strip.(read(hdu, "Name"))),
			D25   = to_f64(read(hdu, "2a")),
			ttype = to_f64(read(hdu, "TType")),
		)
		close(f)
		df
	end

	# R25 = D25 / 2 [arcsec]
	table_1[!, :R25_arcsec] = table_1.D25 .* 30.0

	table_1
end

# ╔═╡ 30e25a58-ca5a-4689-b4ad-9c8dd3404874
md"""
### Table 4: radial profiles
"""

# ╔═╡ c6d3e850-f055-44f2-9bce-8ea9aa44be9d
begin
	#################################################################################
	# Table 4 - Model parameters profiles (one row per annulus). Columns used here:
	#
	#     Name      Galaxy name
	#     Arad      Radius along the semi-major axis [arcsec]
	#     Mdust     log10 dust mass surface density [M⊙ kpc^-2]
	#               (corrected for inclination)
	#     E_Mdust   Upper uncertainty of Mdust [dex]
	#     e_Mdust   Lower uncertainty of Mdust [dex]
	#     Ratio     log10 dust-to-gas ratio (blank -> 0 without HI)
	#     E_Ratio   Upper uncertainty of Ratio [dex]
	#     e_Ratio   Lower uncertainty of Ratio [dex]
	#     f_Ratio   "D": no CO data, M_gas = 1.36 M_HI -> upper limit
	#################################################################################

	# Radial step between annuli [arcsec]
	const STEP_ARCSEC = 48.0

	table_4 = let f = FITS("./data/J_ApJ_701_1965_table4.dat.fits")
		hdu = f[2]
		col(c) = to_f64(read(hdu, c))
		df  = DataFrame(
			name       = String.(strip.(read(hdu, "Name"))),
			r_arcsec   = col("Arad"),
			logMdust   = col("Mdust"),
			E_logMdust = col("E_Mdust"),
			e_logMdust = col("e_Mdust"),
			logDtot    = col("Ratio"),
			E_logDtot  = col("E_Ratio"),
			e_logDtot  = col("e_Ratio"),
			no_CO      = strip.(read(hdu, "f_Ratio")) .== "D",
		)
		close(f)
		df
	end

	# Blank dust-to-gas fields are read as 0 -> no measurement
	blank = (table_4.logDtot .== 0) .& (table_4.E_logDtot .== 0) .& (table_4.e_logDtot .== 0)
	table_4[blank, [:logDtot, :E_logDtot, :e_logDtot]] .= NaN

	# Placeholder rows (upper error equal to the value) -> dropped
	table_4 = table_4[table_4.E_logMdust .!= table_4.logMdust, :]

	# One DataFrame per galaxy, sorted by radius, with every annulus from the centre
	# to the last one (missing annuli added as NaN, i.e. no measurement) and R / R25
	raw_profiles = Dict{String, DataFrame}()
	for g in groupby(table_4, :name)
		name = first(g.name)
		row  = only(eachrow(table_1[table_1.name .== name, :]))
		df   = DataFrame(g)

		for r in setdiff(0.0:STEP_ARCSEC:maximum(df.r_arcsec), df.r_arcsec)
			push!(
				df, 
				(
					name=name, 
					r_arcsec=r, 
					logMdust=NaN, 
					E_logMdust=NaN, 
					e_logMdust=NaN,
					logDtot=NaN, 
					E_logDtot=NaN, 
					e_logDtot=NaN, 
					no_CO=false,
				),
			)
		end

		sort!(df, :r_arcsec)
		df[!, :r_25] = df.r_arcsec ./ row.R25_arcsec
		raw_profiles[name] = df
	end
end;

# ╔═╡ 94c47039-5590-4983-9ea3-9e1a649eda3b
md"""
### Sample selection

**Radial resolution**

The annuli are 48″ apart and the 160 µm PSF is 38″ wide. A galaxy with R25 smaller than two steps (96″, i.e. D25 < 3.2′) has at most two annuli inside R25 (the centre and 48″), each one an average over a large fraction of the optical disc. Its profile carries almost no radial information, and on a fine R / R25 grid it would be mostly interpolation. We keep galaxies with R25 ≥ `MIN_R25_ARCSEC` = 96″, so that every galaxy has at least three annuli at R ≤ R25 (centre, 48″ and 96″).

**Morphological type**

SINGS spans every type: ellipticals and lenticulars (T ≤ 0), spirals (T = 1 -- 8) and irregulars (T = 9 -- 10; NGC 2915 has T = 90 in RC3, an unclassified type). `TTYPE_RANGE` selects by RC3 type. By default all types are kept.
"""

# ╔═╡ 8c251554-84cc-41a0-bd0c-e9b7764bf4e2
begin
	# Minimum R25 [arcsec]: at least three annuli (0, 48″, 96″) at R ≤ R25
	MIN_R25_ARCSEC = 96.0

	# Range of RC3 morphological types kept (inclusive)
	TTYPE_RANGE = (-Inf, Inf)

	# Reason for excluding each galaxy ("" = kept)
	function exclusion_reason(row)
		
		(
			row.R25_arcsec < MIN_R25_ARCSEC && 
			return "R25 < $(MIN_R25_ARCSEC)″"
		)
		
		(
			!(TTYPE_RANGE[1] <= row.ttype <= TTYPE_RANGE[2]) && 
			return "type outside TTYPE_RANGE"
		)
		
		return ""
		
	end

	selection = DataFrame(
		name       = table_1.name,
		R25_arcsec = table_1.R25_arcsec,
		ttype      = table_1.ttype,
		in_table_4 = [haskey(raw_profiles, n) for n in table_1.name],
		excluded   = [exclusion_reason(r) for r in eachrow(table_1)],
	)

	#################################################################################
	# Profiles used: the selected galaxies of Table 4
	#################################################################################
	galaxy_profiles = Dict(
		n => raw_profiles[n] for n in selection.name[selection.excluded .== ""]
		if haskey(raw_profiles, n)
	)
end;

# ╔═╡ a5996970-3fab-426b-8c93-b3681d693ac1
# Galaxies excluded by the selection, or without profiles in Table 4
selection[(selection.excluded .!= "") .| .!selection.in_table_4, :]

# ╔═╡ ccc630b9-9ba1-4718-a56c-f47adb9eaf23
md"""
### Raw profiles of a few galaxies

Annuli with a value, with their asymmetric 1σ errors. Upper limits (no CO data) are drawn as ▼.
"""

# ╔═╡ 0e96cb1f-4f0e-431c-8af5-e8601b007f42
"""
	plot_raw_profiles(column, ylabel; galaxies)

Plot `column` (already a log10 value) against R / R25 for a few `galaxies`, with the
asymmetric errors `E_<column>` (upper) and `e_<column>` (lower). Values flagged as
upper limits (no CO data, only for the dust-to-gas ratio) are drawn as ▼.
"""
function plot_raw_profiles(
	column::Symbol,
	ylabel;
	galaxies::Vector{String}=["NGC 0925", "NGC 7793", "NGC 3031"],
)
	set_theme!(theme_black())
	f  = Figure()
	ax = Axis(
		f[1, 1];
		xlabel=L"R \, / \, R_{25}",
		ylabel,
		xlabelsize=28,
		ylabelsize=28,
		xticklabelsize=20,
		yticklabelsize=20,
	)

	for (k, galaxy) in enumerate(galaxies)
		haskey(galaxy_profiles, galaxy) || continue
		df   = galaxy_profiles[galaxy]
		idxs = findall(isfinite, df[!, column])
		isempty(idxs) && continue

		r  = df.r_25[idxs]
		y  = df[idxs, column]
		lo = abs.(df[idxs, Symbol(:e_, column)])
		hi = abs.(df[idxs, Symbol(:E_, column)])
		c  = Makie.wong_colors()[k]

		lines!(ax, r, y; label=galaxy, color=c)
		errorbars!(ax, r, y, lo, hi; color=c)

		if column == :logDtot
			ul = df.no_CO[idxs]
			scatter!(ax, r[ul], y[ul]; marker=:dtriangle, markersize=14, color=c)
		end
	end

	axislegend(ax)
	return f
end;

# ╔═╡ 9e00b855-f121-4d4f-8628-6675a1504423
plot_raw_profiles(
	:logMdust,
	L"\log_{10} \, \Sigma_\mathrm{dust} \, / \, \mathrm{M_\odot \, kpc^{-2}}",
)

# ╔═╡ 90da80f0-331e-4454-b794-6dae4b8fa55d
plot_raw_profiles(
	:logDtot,
	L"\log_{10} \, M_\mathrm{dust} \, / \, M_\mathrm{gas}",
)

# ╔═╡ 3ebf4244-7fb9-447e-b7c8-3cda3c13eb28
md"""
## Summarized profiles
"""

# ╔═╡ dd668995-e228-4594-bbd1-6c2de06f813b
begin
	# Common radial grid in R / R25 where every profile is evaluated
	const GRID = range(0.0, 1.5, 151)

	# Quantities to summarize: (name, upper-limit flag column or nothing).
	# The dust-to-gas ratios of galaxies without CO data are upper limits.
	const QUANTITIES = [
		(:logMdust, nothing),
		(:logDtot,  :no_CO),
	]

	# Statistics at each grid point and their cumulative probabilities
	# (Gaussian-equivalent median and ±1σ)
	const STAT_NAMES = (:median, :low1, :up1)
	const QUANTILE_P = (median=0.5, low1=0.1587, up1=0.8413)

	# Minimum number of galaxies at a grid point to compute each statistic.
	# At the threshold, about N·p galaxies lie beyond the percentile:
	# 5 for the median, ≈ 2.4 for the 1σ edges.
	const MIN_N = (median=10, low1=15, up1=15)
end;

# ╔═╡ 6a40da74-240c-4e48-b0a4-bd66032ff413
md"""
### Step 1: Values and upper limits on a common grid

The galaxies have different R25, so their annuli (fixed 48″ steps) fall at different R / R25. To combine them, every profile is interpolated on the same grid of 151 points between R / R25 = 0 and 1.5.

**Classifying the annuli**

Each annulus of each quantity first becomes one of three kinds:

  - `Value`: a finite value, not flagged. We use it as given (the tables are already in $\log_{10}$).
  - `Upper limit`: a finite dust-to-gas ratio flagged for missing CO. The value itself is the limit.
  - `No measurement`: a blank field (NaN).

**Classifying the grid points**

A grid point is then decided by the two annuli on either side of it:

| Annulus 1 | Annulus 2 | Grid point | Value at the grid point |
|:--|:--|:--|:--|
| value | value | value | linear interpolation of the log values |
| value | upper limit | upper limit | the larger of the two |
| upper limit | upper limit | upper limit | the larger of the two |
| value | no measurement | no measurement | none |
| upper limit | no measurement | no measurement | none |
| no measurement | no measurement | no measurement | none |

A grid point that falls exactly on an annulus takes that annulus's kind and value, and a grid point outside the first or last annulus of the galaxy is "no measurement" (no extrapolation). A "no measurement" grid point simply leaves that galaxy out of the statistics at that radius.

**Why these rules**

  - The interpolation is linear in the log values because the dust profiles are close to exponential ([Muñoz-Mateos et al. 2009, §4.3.2](https://doi.org/10.1088/0004-637X/701/2/1965)), and a straight line in log space follows an exponential exactly.
  - Between a value and an upper limit, the true value at the grid point is not measured. If the profile changes smoothly between the two annuli, it cannot be above the larger of the two, so that is a safe upper limit.
  - We do not bridge gaps or extrapolate, so we do not guess where the table gives nothing.
"""

# ╔═╡ 626b1aec-dc29-41a6-bd05-dbde0dc35197
begin
	"""
		native_km(logv, is_limit)

	Classify the annuli of one quantity. Returns `(logv, status)`:

	  - Value (finite, not flagged): status 1.
	  - Upper limit (finite and flagged): status 0.
	  - No measurement (NaN): NaN, status NaN.
	"""
	function native_km(logv::AbstractVector, is_limit::AbstractVector{Bool})
		v      = Float64.(logv)
		status = [isfinite(v[i]) ? (is_limit[i] ? 0.0 : 1.0) : NaN for i in eachindex(v)]
		v[isnan.(status)] .= NaN
		return v, status
	end

	"""
		interp_km(r, logv, status, grid)

	Interpolate `(logv, status)` from the annuli at radii `r` onto `grid`:

	  - Both neighbouring annuli are values: value, linear interpolation in log space.
	  - At least one neighbour is an upper limit: upper limit at the larger of the two values (conservative).
	  - At least one neighbour has no measurement: NaN (gaps are not bridged).
	  - Outside the annuli: NaN (no extrapolation).
	"""
	function interp_km(
		r::AbstractVector,
		logv::AbstractVector,
		status::AbstractVector,
		grid,
	)
		out_v = fill(NaN, length(grid))
		out_s = fill(NaN, length(grid))
		length(r) < 2 && return out_v, out_s

		p = sortperm(r)
		r, logv, status = r[p], logv[p], status[p]

		for (i, x) in enumerate(grid)
			(x < r[1] || x > r[end]) && continue

			j = searchsortedlast(r, x)

			# Grid point exactly on an annulus: take it as is
			if r[j] == x
				out_v[i], out_s[i] = logv[j], status[j]
				continue
			end

			a, b = j, j + 1
			(isnan(status[a]) || isnan(status[b])) && continue

			if status[a] == 1 && status[b] == 1
				# Value
				w = (x - r[a]) / (r[b] - r[a])
				out_v[i] = logv[a] + w * (logv[b] - logv[a])
				out_s[i] = 1.0
			else
				# Upper limit
				out_v[i] = max(logv[a], logv[b])
				out_s[i] = 0.0
			end
		end

		return out_v, out_s
	end

	"""
		grid_profiles(galaxies, quantity, limcol)

	For every galaxy, `quantity` and its status on GRID, as a DataFrame with columns
	`<quantity>` and `<quantity>_status`. Values flagged in column `limcol` are upper
	limits; if `limcol` is nothing, there are none.
	"""
	function grid_profiles(galaxies, quantity::Symbol, limcol)
		out = Dict{String, DataFrame}()
		for (name, table) in galaxies
			is_limit = isnothing(limcol) ? falses(nrow(table)) : Bool.(table[!, limcol])
			logv, status = native_km(table[!, quantity], is_limit)
			v, s = interp_km(Float64.(table.r_25), logv, status, GRID)
			out[name] = DataFrame(quantity => v, Symbol(quantity, :_status) => s)
		end
		return out
	end
end;

# ╔═╡ 469122ba-8d0a-4fd5-a229-19b3fcbbcddf
begin
	# For every quantity and galaxy, a DataFrame on GRID with columns:
	#     <q>           log10 value (or log10 upper limit)
	#     <q>_status    1 = value, 0 = upper limit, NaN = no measurement
	km_profiles = Dict(
		q => grid_profiles(galaxy_profiles, q, limcol)
		for (q, limcol) in QUANTITIES
	)
end;

# ╔═╡ 69e0cfa4-b7fe-4deb-a58e-29a7c1604476
md"""
### Step 2: Kaplan–Meier statistics at each grid point

At each grid point we have one value per galaxy, but for the dust-to-gas ratio some of them are only upper limits ("the true value is somewhere below this"). We want the median and the ±1σ percentiles of the distribution of the true values. The simple options are all biased, for example dropping the limits, or treating each limit as if it were the value, pushes the result up, and setting all limits to some floor pushes it down by an arbitrary amount.

The Kaplan–Meier estimator ([Feigelson et al. 1985](https://doi.org/10.1086/163225)) uses each limit for exactly what it says. Conceptually, it works like this:

1. Every galaxy starts with the same weight, 1 / N.
2. Go through the upper limits from the highest to the lowest. Each limit says only that the galaxy lies below that value, so its weight is handed down and shared among all galaxies below it (detections and lower limits), in proportion to the weight they already carry.
3. At the end only detections carry weight. Sorting them, their cumulative weight is the estimated distribution, and the percentiles are read from it.

The dust mass surface density has no upper limits, so for it the estimator reduces to the ordinary percentiles.

**What it cannot do**

An upper limit that is below every value has nowhere to hand its weight. That weight stays undetermined: we only know it lies below the largest of those limits. A percentile that falls inside this undetermined part cannot be estimated, so it is reported as an upper bound equal to that largest limit (`<stat>_ul = true`, drawn as ▼ in the plots).

The statistics describe the scatter between galaxies. The measurement errors of each annulus (~ 0.1 -- 0.3 dex) are not included.
"""

# ╔═╡ cf40c9e9-2e30-4c6e-a9fb-0f41ef6f7eee
begin
	"""
		km_percentile(times, surv, p)

	Percentile from a Kaplan–Meier fit on flipped times t = M − x (ascending in t,
	descending in x). Returns the time where the survival curve first drops below
	`p`, or `nothing` if it never does: then `p` falls in the part of the
	distribution left undetermined by the upper limits.
	"""
	function km_percentile(times::AbstractVector, surv::AbstractVector, p::Real)
		idx = findfirst(s -> s < p, surv)
		return isnothing(idx) ? nothing : times[idx]
	end

	"""
		km_tail_bound(x, status)

	Upper bound for a percentile that cannot be estimated. The undetermined
	probability belongs to the upper limits at or below the lowest value, so any
	such percentile is at most the largest of those limits.
	"""
	function km_tail_bound(x::Vector{Float64}, status::Vector{Bool})
		det = x[status]
		isempty(det) && return maximum(x)
		xmin  = minimum(det)
		stuck = x[.!status .& (x .<= xmin)]
		return isempty(stuck) ? xmin : maximum(stuck)
	end

	"""
		km_bin_stats(x, status)

	Kaplan–Meier statistics of the log10 values `x` (values and upper limits,
	flagged by `status`) of all galaxies at one grid point. Returns
	`(values, is_upper_bound)`, two tuples ordered as STAT_NAMES.

	Survival.jl handles right-censored, positive times, so values are flipped to
	t = M − x with M = max(x) + 1 (Feigelson et al. 1985: F(x) = Ŝ(M − x)).
	The +1 keeps every t ≥ 1, because Survival.jl v0.3 mishandles t = 0.
	"""
	function km_bin_stats(x::Vector{Float64}, status::Vector{Bool})
		(
			length(x) < minimum(MIN_N) &&
			return ntuple(_ -> NaN, length(STAT_NAMES)), ntuple(_ -> false, length(STAT_NAMES))
		)

		bound = km_tail_bound(x, status)

		# Only upper limits: every statistic is just bounded
		any(status) || return ntuple(_ -> bound, length(STAT_NAMES)), ntuple(_ -> true, length(STAT_NAMES))

		M  = maximum(x) + 1.0
		km = fit(KaplanMeier, M .- x, status)

		function q(p)
			t = km_percentile(km.events.time, km.survival, p)
			return isnothing(t) ? (bound, true) : (M - t, false)
		end

		res = map(n -> q(QUANTILE_P[n]), STAT_NAMES)
		return first.(res), last.(res)
	end

	"""
		profile_km_stats(galaxies, quantity)

	Pool `quantity` over all `galaxies` (name => DataFrame on GRID) at each grid point and compute the Kaplan–Meier statistics. Returns a DataFrame with one row per grid point and columns:

	  - median, low1, up1: log10 values (NaN where there are fewer galaxies than MIN_N for that statistic).
	  - median_ul, low1_ul, ...: true where the value is only an upper bound.
	  - N: number of galaxies at the grid point.
	"""
	function profile_km_stats(galaxies::Dict{String, DataFrame}, quantity::Symbol)
		statuscol = Symbol(quantity, :_status)
		dfs   = collect(values(galaxies))
		nbins = length(GRID)

		out = DataFrame([n => fill(NaN, nbins) for n in STAT_NAMES]...)
		for n in STAT_NAMES
			out[!, Symbol(n, :_ul)] = falses(nbins)
		end
		out[!, :N] = zeros(Int, nbins)

		for b in 1:nbins
			# Values and flags of every galaxy with a measurement here
			x, st = Float64[], Bool[]
			for df in dfs
				v, s = df[b, quantity], df[b, statuscol]
				(isnan(v) || isnan(s)) && continue
				push!(x, v)
				push!(st, Bool(s))
			end

			vals, flags = km_bin_stats(x, st)
			for (k, n) in enumerate(STAT_NAMES)
				if length(x) >= MIN_N[n]
					out[b, n]               = vals[k]
					out[b, Symbol(n, :_ul)] = flags[k]
				end
			end
			out[b, :N] = length(x)
		end

		return out
	end
end;

# ╔═╡ ba918073-37c5-4c1e-a1ee-a13e5abba016
#####################################################################################
# Kaplan–Meier statistics on the full grid for every quantity
#####################################################################################
km_stats = Dict(q => profile_km_stats(km_profiles[q], q) for (q, _) in QUANTITIES);

# ╔═╡ be48860b-7bf5-4b2d-a321-816b56f68c29
md"""
### Step 3: Radial range

The profiles in Table 4 end where the infrared SED can no longer be fitted. Beyond that radius a galaxy simply disappears, with no upper limit, so the estimator cannot account for it. The galaxies that disappear first are those with the faintest outer dust, so the galaxies that remain at large radii are biased toward dust-rich ones, and the median there is biased high.

For each quantity we therefore keep the widest R / R25 range where:

1. There are at least `RANGE_MIN_N` = 15 galaxies, so that the median and the 1σ edges are defined;
2. At least a fraction `RANGE_MIN_FRAC` = 0.5 of the galaxies of that quantity still have data, so that the median is not set by a minority of the sample;
3. The median is an actual estimate, not an upper bound.

The global range, used for the saved profiles and the plots, is the intersection of the ranges of both quantities.
"""

# ╔═╡ eadaf88b-3bf4-4f21-ad41-795c16e6f575
begin
	# Galaxies needed for the median and the 1σ edges
	RANGE_MIN_N = MIN_N.low1

	# Minimum fraction of the galaxies of each quantity that must have data
	RANGE_MIN_FRAC = 0.5

	"""
		longest_run(ok)

	Index range of the longest contiguous run of `true` values in `ok`.
	"""
	function longest_run(ok::AbstractVector{Bool})
		best, start = 1:0, 0
		for i in eachindex(ok)
			if ok[i]
				start == 0 && (start = i)
				length(start:i) > length(best) && (best = start:i)
			else
				start = 0
			end
		end
		return best
	end

	# Galaxies with at least one grid point with data, per quantity
	n_total = Dict(
		q => count(df -> any(!isnan, df[!, q]), values(km_profiles[q]))
		for (q, _) in QUANTITIES
	)

	# Valid range of each quantity
	range_runs = Dict(
		q => longest_run(
			(km_stats[q].N .>= max(RANGE_MIN_N, RANGE_MIN_FRAC * n_total[q])) .&
			.!km_stats[q].median_ul
		)
		for (q, _) in QUANTITIES
	)

	# Global range: the intersection of all of them
	RANGE_IDX = maximum(first(range_runs[q]) for (q, _) in QUANTITIES):minimum(last(range_runs[q]) for (q, _) in QUANTITIES)

	(
		isempty(RANGE_IDX) &&
		error("The valid radial ranges of the quantities do not overlap")
	)

	R25_RANGE = (GRID[first(RANGE_IDX)], GRID[last(RANGE_IDX)])
end;

# ╔═╡ fe43f5bd-c87e-45a6-85bf-80cbac325a5a
# Valid range of each quantity and the global range
let
	qs = [q for (q, _) in QUANTITIES]
	DataFrame(
		quantity = [string.(qs)..., "global"],
		R_min    = round.([[GRID[first(range_runs[q])] for q in qs]..., R25_RANGE[1]]; digits=2),
		R_max    = round.([[GRID[last(range_runs[q])] for q in qs]..., R25_RANGE[2]]; digits=2),
	)
end

# ╔═╡ 6563d924-50b9-4061-aff4-3d2e084f15aa
md"""
### Step 4: Smoothing along the radius

With few galaxies and many upper limits, the median and the percentiles can only take the values of the measured galaxies. As the profiles cross each other with radius, a statistic jumps from one galaxy to the next. These jumps are noise of the estimator, not structure in the galaxies The data carry no information on scales smaller than the 160 µm PSF (38″) and the annulus step (48″), which for a typical galaxy of the sample are about 0.15 R25.

So every statistic is averaged over a running window of width `SMOOTH_WIDTH` = 0.15 R25 (15 grid points), with these rules:

1. Grid points where the statistic is NaN are skipped, and stay NaN, so smoothing never extends a profile.
2. Near the ends of the grid the window is cut at the edge.
3. A smoothed value is an upper bound if any value in its window is one.
4. The number of galaxies `N` is not smoothed, and the radial range of Step 3 uses the unsmoothed statistics.

The saved profiles and the plots use the smoothed statistics. Set `SMOOTH_WIDTH = 0` to turn smoothing off.
"""

# ╔═╡ 7beff106-7c92-4933-8e2a-feeb7289b077
begin
	# Width of the running window in R / R25 (0 = no smoothing)
	SMOOTH_WIDTH = 0.15

	"""
		smooth_stats(s, width)

	Running mean of every statistic of `s` (a DataFrame from `profile_km_stats`) over
	a window of `width` in R / R25, centred on each grid point. NaN values are skipped
	and stay NaN; a value is an upper bound if any value in its window is one.
	"""
	function smooth_stats(s::DataFrame, width::Real)
		out = copy(s)
		width <= 0 && return out

		# Half-width in grid points: a window of 2h + 1 points ≈ width
		h = floor(Int, width / (2 * step(GRID)) + 1e-9)
		n = nrow(s)

		for col in STAT_NAMES
			y, ul = s[!, col], s[!, Symbol(col, :_ul)]
			for i in 1:n
				isnan(y[i]) && continue
				w = filter(j -> !isnan(y[j]), max(1, i - h):min(n, i + h))
				out[i, col] = mean(y[w])
				out[i, Symbol(col, :_ul)] = any(ul[w])
			end
		end

		return out
	end

	# Statistics saved and plotted
	stats_out = Dict(
		q => smooth_stats(km_stats[q], SMOOTH_WIDTH) for (q, _) in QUANTITIES
	)
end;

# ╔═╡ 40f30498-167a-4fe1-a4f9-c472e64f6440
md"""
## Save the results
"""

# ╔═╡ f3e8add7-0a84-4612-97fd-c1e4202eed3a
begin
	#################################################################################
	# Final product:
	#
	#     "stats_profiles"    Dict{Symbol, DataFrame}
	#                         for :logMdust and :logDtot (log10 values),
	#                         with columns median, low1, up1
	#     "R25"               Vector{Float64}: R / R25 of each row (within R25_RANGE)
	#
	#     "upper_limits"      Same layout as "stats_profiles" but Bool:
	#                         true where the value is only an upper bound
	#     "n_galaxies"        Dict{Symbol, Vector{Int}}:
	#                         number of galaxies at each R25
	#     "notes"             How the profiles were made
	#################################################################################

	output_profiles = Dict(
		q => stats_out[q][RANGE_IDX, collect(STAT_NAMES)] for (q, _) in QUANTITIES
	)

	output_upper_limits = Dict(
		q => DataFrame([n => stats_out[q][RANGE_IDX, Symbol(n, :_ul)] for n in STAT_NAMES]...)
		for (q, _) in QUANTITIES
	)

	output_n_galaxies = Dict(q => km_stats[q].N[RANGE_IDX] for (q, _) in QUANTITIES)

	output_notes = """
	Munoz-Mateos et al. (2009), CDS J/ApJ/701/1965, tables 1 and 4 (SINGS galaxies).
	logMdust: log10 dust mass surface density [Msun kpc^-2], Draine & Li (2007) fits.
	logDtot: log10 Mdust / (1.36 (M_HI + M_H2)).
	Galaxies with R25 >= $(MIN_R25_ARCSEC) arcsec and RC3 type in $(TTYPE_RANGE): $(length(galaxy_profiles)).
	Dust-to-gas ratios without CO data treated as upper limits.
	Per R/R25: Kaplan-Meier median and 15.87/84.13 percentiles.
	Statistics smoothed with a running window of $(SMOOTH_WIDTH) R25 (0 = none).
	Minimum galaxies per point: $(MIN_N).
	R/R25 range: $(round.(R25_RANGE; digits=3)).
	"""

	jldsave(
		"./muñoz-mateos_2009_vac.jld2";
		stats_profiles = output_profiles,
		R25            = collect(GRID[RANGE_IDX]),
		upper_limits   = output_upper_limits,
		n_galaxies     = output_n_galaxies,
		notes          = output_notes,
	)

end;

# ╔═╡ 07d2b2e5-91e4-41fb-bc3e-22a030da0818
md"""
## Plots
"""

# ╔═╡ 220c6b36-a68c-42c1-9ed9-4b2d71ea32e5
"""
	plot_km_profile(quantity, ylabel; legend_position=:rt)

Median and 1σ band of `quantity` within R25_RANGE. Values that are only upper
bounds are drawn as dashed lines with downward triangles.
"""
function plot_km_profile(quantity::Symbol, ylabel; legend_position=:rt)
	set_theme!(theme_black())
	f  = Figure()
	ax = Axis(
		f[1, 1];
		xlabel=L"R \, / \, R_{25}",
		ylabel,
		xlabelsize=28,
		ylabelsize=28,
		xticklabelsize=20,
		yticklabelsize=20,
	)

	s = stats_out[quantity][RANGE_IDX, :]
	x = collect(GRID[RANGE_IDX])
	c = Makie.wong_colors()
	colours = (median=c[1], low1=c[3], up1=c[3])

	band!(ax, x, s.low1, s.up1; label=L"1 \, \sigma", color=c[3], alpha=0.3)

	lines!(
		ax, 
		x, 
		ifelse.(s.median_ul, NaN, s.median); 
		label="Median", 
		color=c[1], 
		linewidth=3,
	)

	axislegend(ax; position=legend_position)
	return f
end;

# ╔═╡ 39a1fda2-4cba-47a0-bbd2-8649520447d3
plot_km_profile(
	:logMdust,
	L"\log_{10} \, \Sigma_\mathrm{dust} \, / \, \mathrm{M_\odot \, kpc^{-2}}"
)

# ╔═╡ 3c405502-18e2-44a9-a965-46e2ffe09a9b
plot_km_profile(
	:logDtot,
	L"\log_{10} \, M_\mathrm{dust} \, / \, M_\mathrm{gas}"
)

# ╔═╡ b33b1324-8e87-4f02-9f4a-468d77b45f57
md"""
## Dust-to-gas ratio vs. oxygen abundance

Reference relations between the dust-to-gas ratio and the gas-phase oxygen abundance, as in Fig. 16 of [Muñoz-Mateos et al. (2009)](https://doi.org/10.1088/0004-637X/701/2/1965). In all of them ${M}_\text{gas}$ includes helium. The two fits use oxygen abundances on the KK04 calibration ([Kobulnicky et al. (2004)](https://doi.org/10.1086/425299)), the one used by [Muñoz-Mateos et al. (2009)](https://doi.org/10.1088/0004-637X/701/2/1965). The MW scaling is anchored on the Milky Way itself, on the total (gas + dust) abundance scale.

  1. `MW scaling` ([Muñoz-Mateos et al. 2009, §4.3.6, Eq. 6](https://doi.org/10.1088/0004-637X/701/2/1965)): ${M}_\text{dust} / M_\text{gas} = (0.01 / 1.36) \, (\text{O/H}) / {(\text{O/H})}_\text{MW}$, which assumes that every heavy element scales with oxygen and is locked into dust as in the Milky Way, i.e. a constant dust-to-metals ratio (slope 1). It comes from [Draine et al. (2007), §5.2, Eq. 13](https://doi.org/10.1086/518306), written there for the dust-to-hydrogen ratio, ${M}_\text{dust} / M_\text{H} \approx 0.010 \, (\text{O/H}) / {(\text{O/H})}_\text{MW}$; the factor 1.36 converts ${M}_\text{H}$ to ${M}_\text{gas}$ (helium and heavier elements). The factor 0.010 is the dust-to-hydrogen mass ratio of the Milky Way dust models ([Draine & Li 2007, Table 3](https://doi.org/10.1086/511055): 0.0100 -- 0.0104). Muñoz-Mateos et al. (2009) and [Draine et al. (2007, §7.1)](https://doi.org/10.1086/518306) anchor it at the gas-phase abundance of the local Milky Way, 8.59, from absorption-line studies of low-density sight lines ([Cartledge et al. 2004](https://doi.org/10.1086/423270)). Here we anchor it instead at the total (gas + dust) abundance, $12 + \log_{10}{(\text{O/H})}_\text{MW} = 8.69$, the solar value of [Asplund et al. (2009)](https://doi.org/10.1146/annurev.astro.46.060407.145222), which is also the solar abundance used by AREPO. The simulated abundances include the oxygen locked in dust, so the anchor must include it too. Cartledge et al. (2004, §3) infer $86 \pm 51$ ppm of O in dust for their low-density sight lines, assuming that the total ISM abundance is solar (476 ppm), which with their 390 ppm in the gas gives $12 + \log_{10}(\text{O/H}) = 8.68$; [Moustakas et al. (2010, §5)](https://doi.org/10.1088/0067-0049/190/2/233) also quote $\sim 0.1$ dex of O in grains. As the slope is 1, using 8.69 instead of 8.59 lowers the line by 0.10 dex at every abundance. The shaded band is a factor of 2 around the relation, within which the SINGS galaxies follow it (Muñoz-Mateos et al. 2009, with KK04 abundances above 8.9; Draine et al. 2007, §7.1, with PT05 abundances between 8.1 and 8.5).
  2. `Radial fit` ([Muñoz-Mateos et al. 2009, Eq. 7](https://doi.org/10.1088/0004-637X/701/2/1965)): $\log_{10}(M_\text{dust} / M_\text{gas}) = 5.63 + 2.45 \, \log_{10}(\text{O/H})$, a linear fit to the radial profiles of the SINGS galaxies with HI and CO data (their Fig. 16(a)). The data span $12 + \log_{10}(\text{O/H}) \approx 8.55$ -- $9.35$.
  3. `Integrated fit` ([De Vis et al. 2019, §5.3, Table 4](https://doi.org/10.1051/0004-6361/201834444), KK04 row): $\log_{10}(M_\text{dust} / M_\text{gas}) = 1.78 \, [12 + \log_{10}(\text{O/H})] - 18.52$, a power law fitted to the integrated values of the DustPedia late-type galaxies. Their gas mass is $\xi \, (M_\text{HI} + M_\text{H2})$ with $\xi = 1.33$ -- $1.39$ (§4.1), close to the factor 1.36 above.

**Caveats**

  - The absolute oxygen abundance depends strongly on the calibration: KK04 abundances are ~0.6 dex higher than those of [Pilyugin et al. (2005)](https://doi.org/10.1086/432408) ([Moustakas et al. 2010](https://doi.org/10.1088/0067-0049/190/2/233)), so a comparison with simulated metallicities is uncertain by about that much along the x axis. The slopes depend much less on it: 1 (MW scaling), 2.45 (radial fit) and 1.78 (integrated fit).
  - The MW scaling does not depend on the calibration: it is anchored on the Milky Way itself, so it only requires that the anchor and the abundances it is compared with are on the same (total) scale. The calibration enters only when the SINGS galaxies are placed on the x axis. KK04 is the highest of the common calibrations, likely 0.2--0.3 dex too high ([Moustakas et al. 2010, §5](https://doi.org/10.1088/0067-0049/190/2/233)), so on a true abundance scale the SINGS galaxies would move to lower O/H, i.e. above the MW scaling at a given true O/H. Their factor-of-2 agreement with it holds only for a given pairing of dust masses and calibration (KK04 in Muñoz-Mateos et al. 2009, PT05 in Draine et al. 2007), so the band shows where the SINGS galaxies lie relative to the relation, not their position on our x axis.
  - The normalisation of the MW scaling depends on the dust-to-hydrogen ratio of the Milky Way. We keep 0.010, the value of the Draine & Li (2007) Milky Way models, consistent with the dust masses of the SINGS galaxies, also fitted with those models. With current solar abundances, the mass of the condensable elements gives only $\simeq 0.0073$ ([Draine et al. 2007, Table 2](https://doi.org/10.1086/518306)), 0.14 dex lower.
  - The radial fit and the integrated fit are offset by ~0.7 dex at a given abundance. They differ in the dust model ([Draine & Li 2007](https://doi.org/10.1086/511055) vs. [THEMIS](https://doi.org/10.1051/0004-6361/201630225)), in the gas masses (resolved HI + CO vs. integrated HI plus H2 often from a scaling relation) and in the scale (radial annuli vs. whole galaxies).
"""

# ╔═╡ 40f21712-5289-4ddc-a4fe-e54c86db2f2a
begin
	# Total (gas + dust) 12 + log10(O/H) of the local Milky Way: the solar value of
	# Asplund et al. (2009), also used by AREPO. Muñoz-Mateos et al. (2009, Eq. 6) and
	# Draine et al. (2007, §7.1) use the gas-phase value, 8.59 (Cartledge et al. 2004),
	# but the simulated abundances include the oxygen locked in dust
	const OH_MW = 8.69

	# Reference relations: label => log10(M_dust / M_gas) as a function of
	# x = 12 + log10(O/H) (KK04 calibration for the two fits, total abundance for
	# the MW scaling)
	const DG_RELATIONS = [
		"MW scaling (MM09)"     => x -> log10(0.01 / 1.36) + (x - OH_MW),
		"Radial fit (MM09)"     => x -> 5.63 + 2.45 * (x - 12),
		"Integrated (De Vis+19)" => x -> 1.78 * x - 18.52,
	]

	# Range of 12 + log10(O/H) shown, as in Fig. 16 of Muñoz-Mateos et al. (2009)
	const OH_RANGE = (8.4, 9.4)
end;

# ╔═╡ c6a165fe-23e0-4780-9fc1-dd9a97fba51c
let
	set_theme!(theme_black())
	f  = Figure()
	ax = Axis(
		f[1, 1];
		xlabel=L"12 + \log_{10}(\mathrm{O/H}) \; \mathrm{(KK04)}",
		ylabel=L"\log_{10} \, M_\mathrm{dust} \, / \, M_\mathrm{gas}",
		xlabelsize=28,
		ylabelsize=28,
		xticklabelsize=20,
		yticklabelsize=20,
	)

	x = range(OH_RANGE..., 101)
	c = Makie.wong_colors()

	# Factor of 2 around the MW scaling
	mw = last(first(DG_RELATIONS))
	band!(ax, x, mw.(x) .- log10(2), mw.(x) .+ log10(2); color=c[1], alpha=0.25)

	for (k, (label, relation)) in enumerate(DG_RELATIONS)
		lines!(ax, x, relation.(x); color=c[k], linewidth=3, label)
	end

	axislegend(ax; position=:lt)
	f
end

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
CairoMakie = "13f3f980-e62b-5c42-98c6-ff1f3baf88f0"
DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
FITSIO = "525bcba6-941b-5504-bd06-fd0dc1a4d2eb"
JLD2 = "033835bb-8acc-5ee8-8aae-3f567f8a3819"
LaTeXStrings = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
Survival = "8a913413-2070-5976-9d4c-2b364fdc2f7f"

[compat]
CairoMakie = "~0.15.17"
DataFrames = "~1.8.3"
FITSIO = "~0.17.5"
JLD2 = "~0.6.8"
LaTeXStrings = "~1.4.1"
Survival = "~0.3.3"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "a92436743f76fa35a71281f01c63dbc09514352e"

[[deps.ADTypes]]
deps = ["PrecompileTools"]
git-tree-sha1 = "019c53d956dbcded3fd425d05f923dd126e41778"
registries = "General"
uuid = "47edcb42-4c32-4615-8424-f2b9edc5f35b"
version = "1.25.0"

    [deps.ADTypes.extensions]
    ADTypesChainRulesCoreExt = "ChainRulesCore"
    ADTypesConstructionBaseExt = "ConstructionBase"
    ADTypesEnzymeCoreExt = "EnzymeCore"

    [deps.ADTypes.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ConstructionBase = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
    EnzymeCore = "f151be2c-9106-41f4-ab19-57ee4f262869"

[[deps.AbstractFFTs]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "d92ad398961a3ed262d8bf04a1a2b8340f915fef"
registries = "General"
uuid = "621f4979-c628-5d54-868e-fcf4e3e8185c"
version = "1.5.0"

    [deps.AbstractFFTs.extensions]
    AbstractFFTsChainRulesCoreExt = "ChainRulesCore"
    AbstractFFTsTestExt = "Test"

    [deps.AbstractFFTs.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.AbstractTrees]]
git-tree-sha1 = "2d9c9a55f9c93e8887ad391fbae72f8ef55e1177"
registries = "General"
uuid = "1520ce14-60c1-5f80-bbc7-55ef81b5835c"
version = "0.4.5"

[[deps.Accessors]]
deps = ["CompositionsBase", "ConstructionBase", "Dates", "InverseFunctions", "MacroTools"]
git-tree-sha1 = "8c0bc12397dabf5d2dfc4b5763ec463854cc44d3"
registries = "General"
uuid = "7d9f7c33-5ae7-4f3b-8dc6-eff91059b697"
version = "0.1.46"

    [deps.Accessors.extensions]
    AxisKeysExt = "AxisKeys"
    IntervalSetsExt = "IntervalSets"
    LinearAlgebraExt = "LinearAlgebra"
    StaticArraysExt = "StaticArrays"
    StructArraysExt = "StructArrays"
    TestExt = "Test"
    UnitfulExt = "Unitful"

    [deps.Accessors.weakdeps]
    AxisKeys = "94b1ba4f-4ee9-5380-92f1-94cde586c3c5"
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    StructArrays = "09ab397b-f2b6-538f-b94a-2f83cf4a842a"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.Adapt]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "43b7434f232470bc07c45b4807d6ff44a27a827c"
registries = "General"
uuid = "79e6a3ab-5dfb-504d-930d-738a2a938a0e"
version = "4.8.1"
weakdeps = ["SparseArrays", "StaticArrays"]

    [deps.Adapt.extensions]
    AdaptSparseArraysExt = "SparseArrays"
    AdaptStaticArraysExt = "StaticArrays"

[[deps.AdaptiveArrayPools]]
deps = ["Preferences", "Printf", "Random"]
git-tree-sha1 = "86d0ae34bc46373170064ef33c12a303994ab736"
registries = "General"
uuid = "4f381ef7-9af0-4cbe-99d4-cf36d7b0f233"
version = "0.3.12"

    [deps.AdaptiveArrayPools.extensions]
    AdaptiveArrayPoolsCUDAExt = "CUDA"
    AdaptiveArrayPoolsMetalExt = "Metal"

    [deps.AdaptiveArrayPools.weakdeps]
    CUDA = "052768ef-5323-5732-b1bb-66c8b64840ba"
    Metal = "dde4c033-4e86-420c-a63e-0dd931031962"

[[deps.AdaptivePredicates]]
git-tree-sha1 = "7e651ea8d262d2d74ce75fdf47c4d63c07dba7a6"
registries = "General"
uuid = "35492f91-a3bd-45ad-95db-fcad7dcfedb7"
version = "1.2.0"

[[deps.AliasTables]]
deps = ["PtrArrays", "Random"]
git-tree-sha1 = "9876e1e164b144ca45e9e3198d0b689cadfed9ff"
registries = "General"
uuid = "66dad0bd-aa9a-41b7-9441-69ab47430ed8"
version = "1.1.3"

[[deps.Animations]]
deps = ["Colors"]
git-tree-sha1 = "e092fa223bf66a3c41f9c022bd074d916dc303e7"
registries = "General"
uuid = "27a7e980-b3e6-11e9-2bcd-0b925532e340"
version = "0.4.2"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.ArrayInterface]]
deps = ["Adapt", "LinearAlgebra"]
git-tree-sha1 = "9b025f0bb87251c579ae2635fb300ee47c4befa4"
registries = "General"
uuid = "4fba245c-0d91-5ea0-9b3e-6abc04ee57a9"
version = "7.31.0"

    [deps.ArrayInterface.extensions]
    ArrayInterfaceAMDGPUExt = "AMDGPU"
    ArrayInterfaceBandedMatricesExt = "BandedMatrices"
    ArrayInterfaceBlockBandedMatricesExt = "BlockBandedMatrices"
    ArrayInterfaceCUDAExt = "CUDA"
    ArrayInterfaceCUDSSExt = ["CUDSS", "CUDA"]
    ArrayInterfaceChainRulesCoreExt = "ChainRulesCore"
    ArrayInterfaceChainRulesExt = "ChainRules"
    ArrayInterfaceFillArraysExt = "FillArrays"
    ArrayInterfaceForwardDiffExt = "ForwardDiff"
    ArrayInterfaceGPUArraysCoreExt = "GPUArraysCore"
    ArrayInterfaceGPUArraysCoreTrackerExt = ["GPUArraysCore", "Tracker"]
    ArrayInterfaceMetalExt = "Metal"
    ArrayInterfaceReverseDiffExt = "ReverseDiff"
    ArrayInterfaceSparseArraysExt = "SparseArrays"
    ArrayInterfaceStaticArraysCoreExt = "StaticArraysCore"
    ArrayInterfaceTrackerExt = "Tracker"
    ArrayInterfaceUnitfulExt = "Unitful"
    FixedSizeArraysExt = "FixedSizeArrays"

    [deps.ArrayInterface.weakdeps]
    AMDGPU = "21141c5a-9bdb-4563-92ae-f87d6854732e"
    BandedMatrices = "aae01518-5342-5314-be14-df237901396f"
    BlockBandedMatrices = "ffab5731-97b5-5995-9138-79e8c1846df0"
    CUDA = "052768ef-5323-5732-b1bb-66c8b64840ba"
    CUDSS = "45b445bb-4962-46a0-9369-b4df9d0f772e"
    ChainRules = "082447d4-558c-5d27-93f4-14fc19e9eca2"
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    FillArrays = "1a297f60-69ca-5386-bcde-b61e274b549b"
    FixedSizeArrays = "3821ddf9-e5b5-40d5-8e25-6813ab96b5e2"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    GPUArraysCore = "46192b85-c4d5-4398-a991-12ede77f4527"
    Metal = "dde4c033-4e86-420c-a63e-0dd931031962"
    ReverseDiff = "37e2e3b7-166d-5795-8a7a-e32c996b4267"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    StaticArraysCore = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
    Tracker = "9f7883ad-71c0-57eb-9f7f-b5c9e6d3789c"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Automa]]
deps = ["PrecompileTools", "TranscodingStreams"]
git-tree-sha1 = "94eab0b3ccdcac361188cc661daf69d4433c1818"
registries = "General"
uuid = "67c07d97-cdcb-5c2c-af73-a7f9c32a568b"
version = "1.2.0"

[[deps.AxisAlgorithms]]
deps = ["LinearAlgebra", "Random", "SparseArrays", "WoodburyMatrices"]
git-tree-sha1 = "01b8ccb13d68535d73d2b0c23e39bd23155fb712"
registries = "General"
uuid = "13072b0f-2c55-5437-9ae7-d433b7a33950"
version = "1.1.0"

[[deps.AxisArrays]]
deps = ["Dates", "IntervalSets", "IterTools", "RangeArrays"]
git-tree-sha1 = "4126b08903b777c88edf1754288144a0492c05ad"
registries = "General"
uuid = "39de3d68-74b9-583c-8d2d-e117c070f3a9"
version = "0.4.8"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.BaseDirs]]
git-tree-sha1 = "8c290a1b223deaeea9aea44b235d24546da8eb98"
registries = "General"
uuid = "18cc8868-cbac-4acf-b575-c8ff214dc66f"
version = "1.4.0"

[[deps.Bzip2_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "55ec717e96f2198bdc7b46a82cee80437526ae84"
registries = "General"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.11"

[[deps.CEnum]]
git-tree-sha1 = "389ad5c84de1ae7cf0e28e381131c98ea87d54fc"
registries = "General"
uuid = "fa961155-64e5-5f13-b03f-caf6b980ea82"
version = "0.5.0"

[[deps.CFITSIO]]
deps = ["CFITSIO_jll"]
git-tree-sha1 = "8c6b984c3928736d455eb53a6adf881457825269"
registries = "General"
uuid = "3b1b4be9-1499-4b22-8d78-7db3344d1961"
version = "1.7.2"

[[deps.CFITSIO_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "LibCURL_jll", "Libdl", "Zlib_jll"]
git-tree-sha1 = "57ae3edf22a0c6549a239ee798f2eca27cae0754"
registries = "General"
uuid = "b3e40c51-02ae-5482-8a39-3ace5868dcf4"
version = "4.7.0+0"

[[deps.CRC32c]]
uuid = "8bf52ea8-c179-5cab-976a-9e18b702a9bc"
version = "1.11.0"

[[deps.CRlibm]]
deps = ["CRlibm_jll"]
git-tree-sha1 = "1472c64b9dc55740edd9c4a4fa466c40babccfba"
registries = "General"
uuid = "96374032-68de-5a5b-8d9e-752f78720389"
version = "1.2.0"

[[deps.CRlibm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "47c2237c07bf37534f620515e28cc6cf021e6913"
registries = "General"
uuid = "4e9b3aee-d8a1-5a3d-ad8b-7d824db253f0"
version = "1.0.3+0"

[[deps.Cairo]]
deps = ["Cairo_jll", "Colors", "Glib_jll", "Graphics", "Libdl", "Pango_jll"]
git-tree-sha1 = "71aa551c5c33f1a4415867fe06b7844faadb0ae9"
registries = "General"
uuid = "159f3aea-2a34-519c-b102-8c37f9878175"
version = "1.1.1"

[[deps.CairoMakie]]
deps = ["CRC32c", "Cairo", "Cairo_jll", "Colors", "FileIO", "FreeType", "FreeType2_jll", "GeometryBasics", "LinearAlgebra", "Makie", "PrecompileTools"]
git-tree-sha1 = "2d9e0c818e6e5af309192a5b3638c8848c7119b5"
registries = "General"
uuid = "13f3f980-e62b-5c42-98c6-ff1f3baf88f0"
version = "0.15.17"

[[deps.Cairo_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "JLLWrappers", "Libdl", "Pixman_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "0cfb779e24fdced77a05df1dbe99200821a9f563"
registries = "General"
uuid = "83423d85-b0ee-5818-9007-b63ccbeb887a"
version = "1.18.8+1"

[[deps.ChainRulesCore]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "cf1bca728534acd6e1231b1e5d0886d80679003b"
registries = "General"
uuid = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
version = "1.27.0"
weakdeps = ["SparseArrays"]

    [deps.ChainRulesCore.extensions]
    ChainRulesCoreSparseArraysExt = "SparseArrays"

[[deps.ChunkCodecCore]]
git-tree-sha1 = "3496e2b359c27793d12bec54ec94be7983a6ceb2"
registries = "General"
uuid = "0b6fb165-00bc-4d37-ab8b-79f91016dbe1"
version = "1.0.2"

[[deps.ChunkCodecLibZlib]]
deps = ["ChunkCodecCore", "Zlib_jll"]
git-tree-sha1 = "d4101e848e8d3f585d61d244c2fe0c80a70e6b3b"
registries = "General"
uuid = "4c0bbee4-addc-4d73-81a0-b6caacae83c8"
version = "1.1.0"

[[deps.ChunkCodecLibZstd]]
deps = ["ChunkCodecCore", "Zstd_jll"]
git-tree-sha1 = "34d9873079e4cb3d0c62926a225136824677073f"
registries = "General"
uuid = "55437552-ac27-4d47-9aa3-63184e8fd398"
version = "1.0.0"

[[deps.CodecZstd]]
deps = ["TranscodingStreams", "Zstd_jll"]
git-tree-sha1 = "da54a6cd93c54950c15adf1d336cfd7d71f51a56"
registries = "General"
uuid = "6b39b394-51ab-5f42-8807-6242bab2b4c2"
version = "0.8.7"

[[deps.ColorBrewer]]
deps = ["Colors", "JSON"]
git-tree-sha1 = "07da79661b919001e6863b81fc572497daa58349"
registries = "General"
uuid = "a2cac450-b92f-5266-8821-25eda20663c8"
version = "0.4.2"

[[deps.ColorSchemes]]
deps = ["ColorTypes", "ColorVectorSpace", "Colors", "FixedPointNumbers", "PrecompileTools", "Random"]
git-tree-sha1 = "060adaf7a5c2e14bca025edf0eea0206ffdebd87"
registries = "General"
uuid = "35d6a980-a343-548e-a6ea-1d62b119f2f4"
version = "3.32.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "af523e59de94de05b9b367a2ca4d63233aacd222"
registries = "General"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.5"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.ColorVectorSpace]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Requires", "Statistics", "TensorCore"]
git-tree-sha1 = "1b26bfe1e23b0fbf350ef5e37a8608caeeafd9de"
registries = "General"
uuid = "c3611d14-8923-5661-9e6a-0046d554d3a4"
version = "0.11.3"
weakdeps = ["SpecialFunctions"]

    [deps.ColorVectorSpace.extensions]
    SpecialFunctionsExt = "SpecialFunctions"

[[deps.Colors]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Reexport"]
git-tree-sha1 = "0737a3e59f9d94957f5b177fa2ca40901636b85b"
registries = "General"
uuid = "5ae59095-9a9b-59fe-a467-6f913c188581"
version = "0.13.4"

[[deps.CommonSolve]]
deps = ["PrecompileTools"]
git-tree-sha1 = "6c389fa857f6ca5a95474b52a52023fd77f24cb7"
registries = "General"
uuid = "38540f10-b2f7-11e9-35d8-d573e4eb0ff2"
version = "0.2.14"

[[deps.Compat]]
deps = ["TOML", "UUIDs"]
git-tree-sha1 = "9d8a54ce4b17aa5bdce0ea5c34bc5e7c340d16ad"
registries = "General"
uuid = "34da2185-b29b-5c13-b0c7-acf172513d20"
version = "4.18.1"
weakdeps = ["Dates", "LinearAlgebra"]

    [deps.Compat.extensions]
    CompatLinearAlgebraExt = "LinearAlgebra"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.5.5+2"

[[deps.CompositionsBase]]
git-tree-sha1 = "802bb88cd69dfd1509f6670416bd4434015693ad"
registries = "General"
uuid = "a33af91c-f02d-484b-be07-31d278c5ca2b"
version = "0.1.2"
weakdeps = ["InverseFunctions"]

    [deps.CompositionsBase.extensions]
    CompositionsBaseInverseFunctionsExt = "InverseFunctions"

[[deps.ComputePipeline]]
deps = ["Observables", "Preferences"]
git-tree-sha1 = "b56df0c58a9d37b4a926f84f3f4f283a5987680e"
registries = "General"
uuid = "95dc2771-c249-4cd0-9c9f-1f3b4330693c"
version = "0.1.9"

[[deps.ConstructionBase]]
git-tree-sha1 = "b1bc10667320dd5367aff450a992c951ea38fbbc"
registries = "General"
uuid = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
version = "1.6.1"
weakdeps = ["IntervalSets", "LinearAlgebra", "StaticArrays"]

    [deps.ConstructionBase.extensions]
    ConstructionBaseIntervalSetsExt = "IntervalSets"
    ConstructionBaseLinearAlgebraExt = "LinearAlgebra"
    ConstructionBaseStaticArraysExt = "StaticArrays"

[[deps.Contour]]
git-tree-sha1 = "439e35b0b36e2e5881738abc8857bd92ad6ff9a8"
registries = "General"
uuid = "d38c429a-6771-53c6-b99e-75d170b6e991"
version = "0.6.3"

[[deps.CoreMath]]
deps = ["CoreMath_jll"]
git-tree-sha1 = "8c0480f92b1b1796239156a1b9b1bfb1b39499b4"
registries = "General"
uuid = "b7a15901-be09-4a0e-87d2-2e66b0e09b5a"
version = "0.1.0"

[[deps.CoreMath_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a692a4c1dc59a4b8bc0b6403876eb3250fde2bc3"
registries = "General"
uuid = "a38c48d9-6df1-5ac9-9223-b6ada3b5572b"
version = "0.1.0+0"

[[deps.Crayons]]
git-tree-sha1 = "54b76cbb40d9a0f5368c880725b2f141da77c94f"
registries = "General"
uuid = "a8cc5b0e-0ffa-5ad4-8c14-923d3ee1735f"
version = "4.2.0"

[[deps.DataAPI]]
git-tree-sha1 = "abe83f3a2f1b857aac70ef8b269080af17764bbe"
registries = "General"
uuid = "9a962f9c-6df0-11e9-0e5d-c546b8b5ee8a"
version = "1.16.0"

[[deps.DataFrames]]
deps = ["Compat", "DataAPI", "DataStructures", "Future", "InlineStrings", "InvertedIndices", "IteratorInterfaceExtensions", "LinearAlgebra", "Markdown", "Missings", "PooledArrays", "PrecompileTools", "PrettyTables", "Printf", "Random", "Reexport", "SentinelArrays", "SortingAlgorithms", "Statistics", "TableTraits", "Tables", "Unicode"]
git-tree-sha1 = "fd798b61b03b15dda0715aac807885397e6ded88"
registries = "General"
uuid = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
version = "1.8.3"

[[deps.DataStructures]]
deps = ["OrderedCollections"]
git-tree-sha1 = "50fc132ca085b05b7e09fe54447adc179c96df41"
registries = "General"
uuid = "864edb3b-99cc-5e75-8d2d-829cb0a9cfe8"
version = "0.19.7"

[[deps.DataValueInterfaces]]
git-tree-sha1 = "bfc1187b79289637fa0ef6d4436ebdfe6905cbd6"
registries = "General"
uuid = "e2d170a0-9d28-54be-80f0-106bbe20a464"
version = "1.0.0"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.DelaunayTriangulation]]
deps = ["AdaptivePredicates", "EnumX", "ExactPredicates", "Random"]
git-tree-sha1 = "e1e28f37cbdca4b594ad86ecfe2ee8f25796ebff"
registries = "General"
uuid = "927a84f5-c5f4-47a5-9785-b46e178433df"
version = "1.7.0"

[[deps.DifferentiationInterface]]
deps = ["ADTypes", "LinearAlgebra"]
git-tree-sha1 = "4b6690f3770daf596a0a092203a2e6130d34c53b"
registries = "General"
uuid = "a0c0ee7d-e4b9-4e03-894e-1c5f64a51d63"
version = "0.7.22"

    [deps.DifferentiationInterface.extensions]
    DifferentiationInterfaceChainRulesCoreExt = "ChainRulesCore"
    DifferentiationInterfaceDiffractorExt = "Diffractor"
    DifferentiationInterfaceEnzymeExt = ["EnzymeCore", "Enzyme"]
    DifferentiationInterfaceFastDifferentiationExt = "FastDifferentiation"
    DifferentiationInterfaceFiniteDiffExt = "FiniteDiff"
    DifferentiationInterfaceFiniteDifferencesExt = "FiniteDifferences"
    DifferentiationInterfaceForwardDiffExt = ["ForwardDiff", "DiffResults"]
    DifferentiationInterfaceGPUArraysCoreExt = ["GPUArraysCore", "Adapt"]
    DifferentiationInterfaceGTPSAExt = "GTPSA"
    DifferentiationInterfaceHyperHessiansExt = "HyperHessians"
    DifferentiationInterfaceMooncakeExt = "Mooncake"
    DifferentiationInterfacePolyesterForwardDiffExt = ["PolyesterForwardDiff", "ForwardDiff", "DiffResults"]
    DifferentiationInterfaceReverseDiffExt = ["ReverseDiff", "DiffResults"]
    DifferentiationInterfaceSparseArraysExt = "SparseArrays"
    DifferentiationInterfaceSparseConnectivityTracerExt = "SparseConnectivityTracer"
    DifferentiationInterfaceSparseMatrixColoringsExt = "SparseMatrixColorings"
    DifferentiationInterfaceStaticArraysExt = "StaticArrays"
    DifferentiationInterfaceSymbolicsExt = "Symbolics"
    DifferentiationInterfaceTrackerExt = "Tracker"
    DifferentiationInterfaceZygoteExt = ["Zygote", "ForwardDiff"]

    [deps.DifferentiationInterface.weakdeps]
    Adapt = "79e6a3ab-5dfb-504d-930d-738a2a938a0e"
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    DiffResults = "163ba53b-c6d8-5494-b064-1a9d43ac40c5"
    Diffractor = "9f5e2b26-1114-432f-b630-d3fe2085c51c"
    Enzyme = "7da242da-08ed-463a-9acd-ee780be4f1d9"
    EnzymeCore = "f151be2c-9106-41f4-ab19-57ee4f262869"
    FastDifferentiation = "eb9bf01b-bf85-4b60-bf87-ee5de06c00be"
    FiniteDiff = "6a86dc24-6348-571c-b903-95158fe2bd41"
    FiniteDifferences = "26cc04aa-876d-5657-8c51-4c34ba976000"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    GPUArraysCore = "46192b85-c4d5-4398-a991-12ede77f4527"
    GTPSA = "b27dd330-f138-47c5-815b-40db9dd9b6e8"
    HyperHessians = "06b494a0-c8e0-40cc-ad32-d99506a00a6c"
    Mooncake = "da2b9cff-9c12-43a0-ae48-6db2b0edb7d6"
    PolyesterForwardDiff = "98d1487c-24ca-40b6-b7ab-df2af84e126b"
    ReverseDiff = "37e2e3b7-166d-5795-8a7a-e32c996b4267"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    SparseConnectivityTracer = "9f842d2f-2579-4b1d-911e-f412cf18a3f5"
    SparseMatrixColorings = "0a514795-09f3-496d-8182-132a7b665d35"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    Symbolics = "0c5d862f-8b57-4792-8d23-62f2024744c7"
    Tracker = "9f7883ad-71c0-57eb-9f7f-b5c9e6d3789c"
    Zygote = "e88e6eb3-aa80-5325-afca-941959d7151f"

[[deps.Distributed]]
deps = ["Random", "Serialization", "Sockets"]
uuid = "8ba89e20-285c-5b6f-9357-94700520ee1b"
version = "1.11.0"

[[deps.Distributions]]
deps = ["AliasTables", "FillArrays", "LinearAlgebra", "PDMats", "Printf", "QuadGK", "Random", "Roots", "SpecialFunctions", "Statistics", "StatsAPI", "StatsBase", "StatsFuns"]
git-tree-sha1 = "ab2651d60613fd4d0f0a2fdf8ce25a6c832762be"
registries = "General"
uuid = "31c24e10-a181-5473-b8eb-7969acd0382f"
version = "0.25.136"

    [deps.Distributions.extensions]
    DistributionsChainRulesCoreExt = "ChainRulesCore"
    DistributionsDensityInterfaceExt = "DensityInterface"
    DistributionsSparseConnectivityTracerExt = "SparseConnectivityTracer"
    DistributionsTestExt = "Test"

    [deps.Distributions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    DensityInterface = "b429d917-457f-4dbc-8f4c-0cc954292b1d"
    SparseConnectivityTracer = "9f842d2f-2579-4b1d-911e-f412cf18a3f5"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.DocStringExtensions]]
git-tree-sha1 = "38ef52f18cbdfa783ec6c25acc23fb1e8525ec16"
registries = "General"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.10.2"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

[[deps.EarCut_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Pkg"]
git-tree-sha1 = "e3290f2d49e661fbd94046d7e3726ffcb2d41053"
registries = "General"
uuid = "5ae413db-bbd1-5e63-b57d-d24a61df00f5"
version = "2.2.4+0"

[[deps.EnumX]]
git-tree-sha1 = "c49898e8438c828577f04b92fc9368c388ac783c"
registries = "General"
uuid = "4e289a0a-7415-4d19-859d-a7e5c4648b56"
version = "1.0.7"

[[deps.ExactPredicates]]
deps = ["IntervalArithmetic", "Random", "StaticArrays"]
git-tree-sha1 = "2224eaa9f258af75efecd184242a745db6425a43"
registries = "General"
uuid = "429591f6-91af-11e9-00e2-59fbe8cec110"
version = "2.3.0"

[[deps.Expat_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "30fbbf8fb9d4e5d3264b4eb10c04f8a9ebaf9381"
registries = "General"
uuid = "2e619515-83b5-522b-bb60-26c02a35a201"
version = "2.11.0+0"

[[deps.FFMPEG_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "JLLWrappers", "LAME_jll", "Libdl", "Ogg_jll", "OpenSSL_jll", "Opus_jll", "PCRE2_jll", "Zlib_jll", "libaom_jll", "libass_jll", "libfdk_aac_jll", "libva_jll", "libvorbis_jll", "x264_jll", "x265_jll"]
git-tree-sha1 = "0e882760626767d5406472c645751551a8bb34fd"
registries = "General"
uuid = "b22a6f82-2f65-5046-a5b2-351ab43fb4e5"
version = "9.1.0+0"

[[deps.FFTA]]
deps = ["AbstractFFTs", "DocStringExtensions", "LinearAlgebra", "MuladdMacro", "Primes", "Random", "Reexport"]
git-tree-sha1 = "f4d904e7ff5aadd8e7fe9ab8544a0a295dfa8904"
registries = "General"
uuid = "b86e33f2-c0db-4aa1-a6e0-ab43e668529e"
version = "0.3.3"

[[deps.FITSIO]]
deps = ["CFITSIO", "Printf", "Reexport", "Tables"]
git-tree-sha1 = "f57de3f533590c785210893030736dc11c4a4afb"
registries = "General"
uuid = "525bcba6-941b-5504-bd06-fd0dc1a4d2eb"
version = "0.17.5"

[[deps.FastInterpolations]]
deps = ["AdaptiveArrayPools", "HelpPlots", "LinearAlgebra", "Preferences", "Printf"]
git-tree-sha1 = "f7bcd496f0a2e4e1174e7e1f667f27fb671fd7df"
registries = "General"
uuid = "9ea80cae-fc13-4c00-8066-6eaedb12f34b"
version = "0.4.20"

    [deps.FastInterpolations.extensions]
    FastInterpolationsChainRulesCoreExt = "ChainRulesCore"
    FastInterpolationsColorVectorSpaceExt = ["ColorTypes", "ColorVectorSpace"]
    FastInterpolationsEnzymeExt = "Enzyme"
    FastInterpolationsForwardDiffExt = "ForwardDiff"
    FastInterpolationsRecipesBaseExt = "RecipesBase"
    FastInterpolationsSymbolicsExt = ["Symbolics", "SymbolicUtils"]

    [deps.FastInterpolations.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ColorTypes = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
    ColorVectorSpace = "c3611d14-8923-5661-9e6a-0046d554d3a4"
    Enzyme = "7da242da-08ed-463a-9acd-ee780be4f1d9"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    RecipesBase = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
    SymbolicUtils = "d1185830-fcd6-423d-90d6-eec64667417b"
    Symbolics = "0c5d862f-8b57-4792-8d23-62f2024744c7"

[[deps.FileIO]]
deps = ["Pkg", "Requires", "UUIDs"]
git-tree-sha1 = "6621fef488e496356c9c9625d0562c12a6070819"
registries = "General"
uuid = "5789e2e9-d7fb-5bc7-8068-2c6fae9b9549"
version = "1.20.0"

    [deps.FileIO.extensions]
    HTTPExt = "HTTP"

    [deps.FileIO.weakdeps]
    HTTP = "cd3eb016-35fb-5094-929b-558a96fad6f3"

[[deps.FilePaths]]
deps = ["FilePathsBase", "MacroTools", "Reexport"]
git-tree-sha1 = "a1b2fbfe98503f15b665ed45b3d149e5d8895e4c"
registries = "General"
uuid = "8fc22ac5-c921-52a6-82fd-178b2807b824"
version = "0.9.0"

    [deps.FilePaths.extensions]
    FilePathsGlobExt = "Glob"
    FilePathsURIParserExt = "URIParser"
    FilePathsURIsExt = "URIs"

    [deps.FilePaths.weakdeps]
    Glob = "c27321d9-0574-5035-807b-f59d2c89b15c"
    URIParser = "30578b45-9adc-5946-b283-645ec420af67"
    URIs = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"

[[deps.FilePathsBase]]
deps = ["Compat", "Dates"]
git-tree-sha1 = "1127138be4906b9db67c48daee31237296f9d442"
registries = "General"
uuid = "48062228-2e41-5def-b9a4-89aafe57970f"
version = "0.9.25"

    [deps.FilePathsBase.extensions]
    FilePathsBaseMmapExt = "Mmap"
    FilePathsBaseTestExt = "Test"

    [deps.FilePathsBase.weakdeps]
    Mmap = "a63ad114-7e13-5084-954f-fe012c677804"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FillArrays]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "889174c6aef868dc0e5f083dd6d94b4d3b786d7f"
registries = "General"
uuid = "1a297f60-69ca-5386-bcde-b61e274b549b"
version = "1.19.0"
weakdeps = ["PDMats", "SparseArrays", "StaticArrays", "Statistics"]

    [deps.FillArrays.extensions]
    FillArraysPDMatsExt = "PDMats"
    FillArraysSparseArraysExt = "SparseArrays"
    FillArraysStaticArraysExt = "StaticArrays"
    FillArraysStatisticsExt = "Statistics"

[[deps.FiniteDiff]]
deps = ["ArrayInterface", "LinearAlgebra", "Setfield"]
git-tree-sha1 = "5031f23e040bf17082e5b52422d77b5e844eefb1"
registries = "General"
uuid = "6a86dc24-6348-571c-b903-95158fe2bd41"
version = "2.33.0"

    [deps.FiniteDiff.extensions]
    FiniteDiffBandedMatricesExt = "BandedMatrices"
    FiniteDiffBlockBandedMatricesExt = "BlockBandedMatrices"
    FiniteDiffSparseArraysExt = "SparseArrays"
    FiniteDiffStaticArraysExt = "StaticArrays"

    [deps.FiniteDiff.weakdeps]
    BandedMatrices = "aae01518-5342-5314-be14-df237901396f"
    BlockBandedMatrices = "ffab5731-97b5-5995-9138-79e8c1846df0"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
registries = "General"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Fontconfig_jll]]
deps = ["Artifacts", "Bzip2_jll", "Expat_jll", "FreeType2_jll", "JLLWrappers", "Libdl", "Libuuid_jll", "Zlib_jll"]
git-tree-sha1 = "8de1957ed91ce3a9b03882a5759c151929a9aa06"
registries = "General"
uuid = "a3f928ae-7b40-5064-980b-68af3947d34b"
version = "2.18.4+0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
registries = "General"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.FreeType]]
deps = ["CEnum", "FreeType2_jll"]
git-tree-sha1 = "907369da0f8e80728ab49c1c7e09327bf0d6d999"
registries = "General"
uuid = "b38be410-82b0-50bf-ab77-7b57e271db43"
version = "4.1.1"

[[deps.FreeType2_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "70329abc09b886fd2c5d94ad2d9527639c421e3e"
registries = "General"
uuid = "d7e528f0-a631-5988-bf34-fe36492bcfd7"
version = "2.14.3+1"

[[deps.FreeTypeAbstraction]]
deps = ["BaseDirs", "ColorVectorSpace", "Colors", "FreeType", "GeometryBasics", "Mmap"]
git-tree-sha1 = "4ebb930ef4a43817991ba35db6317a05e59abd11"
registries = "General"
uuid = "663a7486-cb36-511b-a19d-713bb74d65c9"
version = "0.10.8"

[[deps.FriBidi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e894be022a2eba58463939f1bf1f7f7006f27f52"
registries = "General"
uuid = "559328eb-81f9-559d-9380-de523a88c83c"
version = "1.0.19+0"

[[deps.Future]]
deps = ["Random"]
uuid = "9fa8497b-333b-5362-9e8d-4d0656e87820"
version = "1.11.0"

[[deps.Gamma]]
deps = ["LogExpFunctions"]
git-tree-sha1 = "03533a5f60c8592bc2c9d116350a3625d74dadc1"
registries = "General"
uuid = "a0844989-3bd2-4988-8bea-c9407ab0941b"
version = "1.2.2"

[[deps.GeometryBasics]]
deps = ["EarCut_jll", "LinearAlgebra", "PrecompileTools", "Random", "StaticArrays"]
git-tree-sha1 = "ec46c5825710fa1a15d468acb2d93cc939a7a5fe"
registries = "General"
uuid = "5c1252a2-5f33-56bf-86c9-59e7332b4326"
version = "0.5.13"

    [deps.GeometryBasics.extensions]
    ExtentsExt = "Extents"
    GeometryBasicsGeoInterfaceExt = "GeoInterface"
    IntervalSetsExt = "IntervalSets"

    [deps.GeometryBasics.weakdeps]
    Extents = "411431e0-e8b7-467b-b5e0-f676ba4f2910"
    GeoInterface = "cf35fbd7-0cd7-5166-be24-54bfbe79505f"
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"

[[deps.GettextRuntime_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "Libiconv_jll"]
git-tree-sha1 = "45288942190db7c5f760f59c04495064eedf9340"
registries = "General"
uuid = "b0724c58-0f36-5564-988d-3bb0596ebc4a"
version = "0.22.4+0"

[[deps.Giflib_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a3efbbc027441271444dcd0c0a46f2d119dc4329"
registries = "General"
uuid = "59f7168a-df46-5410-90c8-f2779963d0ec"
version = "6.1.3+0"

[[deps.Glib_jll]]
deps = ["Artifacts", "GettextRuntime_jll", "JLLWrappers", "Libdl", "Libffi_jll", "Libiconv_jll", "Libmount_jll", "PCRE2_jll", "Zlib_jll"]
git-tree-sha1 = "7c974f765a6f6d013e22769fc39492625b4dc10d"
registries = "General"
uuid = "7746bdde-850d-59dc-9ae8-88ece973131d"
version = "2.90.3+0"

[[deps.Graphics]]
deps = ["Colors", "LinearAlgebra", "NaNMath"]
git-tree-sha1 = "a641238db938fff9b2f60d08ed9030387daf428c"
registries = "General"
uuid = "a2bd30eb-e257-5431-a919-1863eab51364"
version = "1.1.3"

[[deps.Graphite2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "69ffb934a5c5b7e086a0b4fee3427db2556fba6e"
registries = "General"
uuid = "3b182d85-2403-5c21-9c21-1e1f0cc25472"
version = "1.3.16+0"

[[deps.GridLayoutBase]]
deps = ["GeometryBasics", "InteractiveUtils", "Observables"]
git-tree-sha1 = "ef70da5e123a06a29e2d6ddff0f09985bc226491"
registries = "General"
uuid = "3955a311-db13-416c-9275-1d80ed98e5e9"
version = "0.11.3"

[[deps.HarfBuzz_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "Graphite2_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "3373195b17beba7ccc1c82f00db9859e82f74c6b"
registries = "General"
uuid = "2e76f6c2-a576-52d4-95c1-20adfe4de566"
version = "100.15002.0+0"

[[deps.HashArrayMappedTries]]
git-tree-sha1 = "2eaa69a7cab70a52b9687c8bf950a5a93ec895ae"
registries = "General"
uuid = "076d061b-32b6-4027-95e0-9a2c6f6d7e74"
version = "0.2.0"

[[deps.HelpPlots]]
git-tree-sha1 = "4b09f61ba5ab9242250855d44cf8747d0d43b981"
registries = "General"
uuid = "5880b2e8-ad0a-48c9-bacd-30dc9c1357e0"
version = "1.1.1"

    [deps.HelpPlots.extensions]
    HelpPlotsExt = "Plots"

    [deps.HelpPlots.weakdeps]
    Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"

[[deps.HypergeometricFunctions]]
deps = ["Gamma", "LinearAlgebra"]
git-tree-sha1 = "c28dceeadc1c9c699656a3ac9d63f79cfaa17472"
registries = "General"
uuid = "34004b35-14d8-5ef3-9330-4cdb6864b03a"
version = "0.3.31"

[[deps.ImageAxes]]
deps = ["AxisArrays", "ImageBase", "ImageCore", "Reexport", "SimpleTraits"]
git-tree-sha1 = "e12629406c6c4442539436581041d372d69c55ba"
registries = "General"
uuid = "2803e5a7-5153-5ecf-9a86-9b4c37f5f5ac"
version = "0.6.12"

[[deps.ImageBase]]
deps = ["ImageCore", "Reexport"]
git-tree-sha1 = "eb49b82c172811fd2c86759fa0553a2221feb909"
registries = "General"
uuid = "c817782e-172a-44cc-b673-b171935fbb9e"
version = "0.1.7"

[[deps.ImageCore]]
deps = ["ColorVectorSpace", "Colors", "FixedPointNumbers", "MappedArrays", "MosaicViews", "OffsetArrays", "PaddedViews", "PrecompileTools", "Reexport"]
git-tree-sha1 = "8c193230235bbcee22c8066b0374f63b5683c2d3"
registries = "General"
uuid = "a09fc81d-aa75-5fe9-8630-4744c3626534"
version = "0.10.5"

[[deps.ImageIO]]
deps = ["FileIO", "IndirectArrays", "JpegTurbo", "LazyModules", "Netpbm", "OpenEXR", "PNGFiles", "QOI", "Sixel", "TiffImages", "UUIDs", "WebP"]
git-tree-sha1 = "f0f005f997dfb8c5fe23920d99458a9619873893"
registries = "General"
uuid = "82e4d734-157c-48bb-816b-45c225c6df19"
version = "0.6.10"

[[deps.ImageMetadata]]
deps = ["AxisArrays", "ImageAxes", "ImageBase", "ImageCore"]
git-tree-sha1 = "2a81c3897be6fbcde0802a0ebe6796d0562f63ec"
registries = "General"
uuid = "bc367c6b-8a6b-528e-b4bd-a4b897500b49"
version = "0.9.10"

[[deps.Imath_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "dcc8d0cd653e55213df9b75ebc6fe4a8d3254c65"
registries = "General"
uuid = "905a6f67-0a94-5f89-b386-d35d92009cd1"
version = "3.2.2+0"

[[deps.IndirectArrays]]
git-tree-sha1 = "012e604e1c7458645cb8b436f8fba789a51b257f"
registries = "General"
uuid = "9b13fd28-a010-5f03-acff-a1bbcff69959"
version = "1.0.0"

[[deps.Inflate]]
git-tree-sha1 = "d1b1b796e47d94588b3757fe84fbf65a5ec4a80d"
registries = "General"
uuid = "d25df0c9-e2be-5dd7-82c8-3ad0b3e990b9"
version = "0.1.5"

[[deps.InlineStrings]]
git-tree-sha1 = "6e0a59a838f58259f49474e913e39c23e8ca1366"
registries = "General"
uuid = "842dd82b-1e85-43dc-bf29-5d0ee9dffc48"
version = "2.0.1"

    [deps.InlineStrings.extensions]
    ArrowTypesExt = "ArrowTypes"
    ParsersExt = "Parsers"
    SerializationExt = "Serialization"

    [deps.InlineStrings.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"
    Parsers = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
    Serialization = "9e88b42a-f829-5b0c-bbe9-9e923198166b"

[[deps.IntegerMathUtils]]
git-tree-sha1 = "c72458f1962faeb003bf23cbdb75164fe6280906"
registries = "General"
uuid = "18e54dd8-cb9d-406c-a71d-865a43cbb235"
version = "0.1.4"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.Interpolations]]
deps = ["Adapt", "AxisAlgorithms", "ChainRulesCore", "LinearAlgebra", "OffsetArrays", "Random", "Ratios", "SharedArrays", "SparseArrays", "StaticArrays", "WoodburyMatrices"]
git-tree-sha1 = "48922d06068130f87e43edef52382e6a94305ae6"
registries = "General"
uuid = "a98d9a8b-a2ab-59e6-89dd-64a1c18fca59"
version = "0.16.3"

    [deps.Interpolations.extensions]
    InterpolationsForwardDiffExt = "ForwardDiff"
    InterpolationsUnitfulExt = "Unitful"

    [deps.Interpolations.weakdeps]
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.IntervalArithmetic]]
deps = ["CRlibm", "CoreMath", "MacroTools", "OpenBLASConsistentFPCSR_jll", "Random", "RoundingEmulator"]
git-tree-sha1 = "ca1546781af3cc191aaecdc3ff448e835554f72e"
registries = "General"
uuid = "d1acc4aa-44c8-5952-acd4-ba5d80a2a253"
version = "1.0.16"

    [deps.IntervalArithmetic.extensions]
    IntervalArithmeticArblibExt = "Arblib"
    IntervalArithmeticDiffRulesExt = "DiffRules"
    IntervalArithmeticForwardDiffExt = "ForwardDiff"
    IntervalArithmeticIntervalSetsExt = "IntervalSets"
    IntervalArithmeticIrrationalConstantsExt = "IrrationalConstants"
    IntervalArithmeticLinearAlgebraExt = "LinearAlgebra"
    IntervalArithmeticMakieExt = "Makie"
    IntervalArithmeticRecipesBaseExt = "RecipesBase"
    IntervalArithmeticSparseArraysExt = "SparseArrays"

    [deps.IntervalArithmetic.weakdeps]
    Arblib = "fb37089c-8514-4489-9461-98f9c8763369"
    DiffRules = "b552c78f-8df3-52c6-915a-8e097449b14b"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    IrrationalConstants = "92d709cd-6900-40b7-9082-c6be49f344b6"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    Makie = "ee78f7c6-11fb-53f2-987a-cfe4a2b5a57a"
    RecipesBase = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"

[[deps.IntervalSets]]
git-tree-sha1 = "0db6aea5b64caa1c47e9fdd27394f0296f05e8bf"
registries = "General"
uuid = "8197267c-284f-5f27-9208-e0e47529a953"
version = "0.7.15"

    [deps.IntervalSets.extensions]
    IntervalSetsMakieExt = "Makie"
    IntervalSetsRandomExt = "Random"
    IntervalSetsRecipesBaseExt = "RecipesBase"
    IntervalSetsStatisticsExt = "Statistics"

    [deps.IntervalSets.weakdeps]
    Makie = "ee78f7c6-11fb-53f2-987a-cfe4a2b5a57a"
    Random = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
    RecipesBase = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
    Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[[deps.InverseFunctions]]
git-tree-sha1 = "5cc6ad3e2bfc75a11eed92632ee341d37f4a4536"
registries = "General"
uuid = "3587e190-3f89-42d0-90ee-14403ec27112"
version = "0.1.18"

    [deps.InverseFunctions.extensions]
    InverseFunctionsDatesExt = "Dates"
    InverseFunctionsTestExt = "Test"

    [deps.InverseFunctions.weakdeps]
    Dates = "ade2ca70-3891-5945-98fb-dc099432e06a"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.InvertedIndices]]
git-tree-sha1 = "6da3c4316095de0f5ee2ebd875df8721e7e0bdbe"
registries = "General"
uuid = "41ab1584-1d38-5bbf-9106-f11c6c58b48f"
version = "1.3.1"

[[deps.IrrationalConstants]]
git-tree-sha1 = "d22e8bdb3f03c300a103ff23c0dd5a654c6701de"
registries = "General"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.7"

[[deps.Isoband]]
deps = ["isoband_jll"]
git-tree-sha1 = "f9b6d97355599074dc867318950adaa6f9946137"
registries = "General"
uuid = "f1662d9f-8043-43de-a69a-05efc1cc6ff4"
version = "0.1.1"

[[deps.IterTools]]
git-tree-sha1 = "123311cf9834c6ee6a8347bba9af68f255615391"
registries = "General"
uuid = "c8e1da08-722c-5040-9ed9-7db0dc04731e"
version = "1.11.0"

[[deps.IteratorInterfaceExtensions]]
git-tree-sha1 = "a3f24677c21f5bbe9d2a714f95dcd58337fb2856"
registries = "General"
uuid = "82899510-4779-5014-852e-03e436cf321d"
version = "1.0.0"

[[deps.JLD2]]
deps = ["ChunkCodecCore", "ChunkCodecLibZlib", "ChunkCodecLibZstd", "FileIO", "MacroTools", "Mmap", "OrderedCollections", "PrecompileTools", "ScopedValues"]
git-tree-sha1 = "1f4b56dfc4b7f9cf4828bcc46ab58fdca4a1a0f6"
registries = "General"
uuid = "033835bb-8acc-5ee8-8aae-3f567f8a3819"
version = "0.6.8"

    [deps.JLD2.extensions]
    UnPackExt = "UnPack"

    [deps.JLD2.weakdeps]
    UnPack = "3a884ed6-31ef-47d7-9d2a-63182c4928ed"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
registries = "General"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

[[deps.JSON]]
deps = ["Dates", "Logging", "Parsers", "PrecompileTools", "StructUtils", "UUIDs", "Unicode"]
git-tree-sha1 = "4cd7f6d1d468bbc41941a25015962e4d6a7f0442"
registries = "General"
uuid = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
version = "1.14.0"

    [deps.JSON.extensions]
    JSONArrowExt = ["ArrowTypes"]
    JSONSerializationExt = ["Serialization"]

    [deps.JSON.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"
    Serialization = "9e88b42a-f829-5b0c-bbe9-9e923198166b"

[[deps.JpegTurbo]]
deps = ["CEnum", "FileIO", "ImageCore", "JpegTurbo_jll", "TOML"]
git-tree-sha1 = "9496de8fb52c224a2e3f9ff403947674517317d9"
registries = "General"
uuid = "b835a17e-a41a-41e7-81f0-2f016b05efe0"
version = "0.1.6"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "0853ba3eb77ef3747a5d38f9e910ef8e6011bd88"
registries = "General"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.2.2"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.KernelDensity]]
deps = ["Distributions", "DocStringExtensions", "FFTA", "Interpolations", "StatsBase"]
git-tree-sha1 = "19fa81989298fc2fb103fee29b03c5284f17e8a5"
registries = "General"
uuid = "5ab0869b-81aa-558d-bb23-cbf5423bbe9b"
version = "0.6.13"

[[deps.LAME_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl", "mpg123_jll"]
git-tree-sha1 = "a3ed447e7065d2860d1db8f8f2c16458e71b7c8a"
registries = "General"
uuid = "c1c5ebd0-6772-5130-a774-d5fcae4a789d"
version = "4.1.0"

[[deps.LERC_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "ecb9fa57cbe5b2be60d908c00825e1c725ecfe35"
registries = "General"
uuid = "88015f11-f218-50d7-93a8-a6af411a945d"
version = "4.3.1"

[[deps.LLVMOpenMP_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e5b100780d4d30d63b4618d7930d48af409c1772"
registries = "General"
uuid = "1d63c593-3942-5779-bab2-d838dc0a180e"
version = "23.1.1+0"

[[deps.LaTeXStrings]]
git-tree-sha1 = "f88f3ccef05a6a72a0cf0ed417c8fd68530f4ab2"
registries = "General"
uuid = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
version = "1.4.1"

[[deps.LazyJLLWrappers]]
deps = ["Artifacts", "Libdl", "Pkg", "Preferences", "TOML"]
git-tree-sha1 = "4753919f2a12d14862eab9e4e4cfa2ed08af48d3"
registries = "General"
uuid = "21706172-204c-4d4f-5420-656854206f44"
version = "1.2.7"

[[deps.LazyModules]]
git-tree-sha1 = "a560dd966b386ac9ae60bdd3a3d3a326062d3c3e"
registries = "General"
uuid = "8cdb02fc-e678-4876-92c5-9defec4f444e"
version = "0.3.1"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "1.0.0"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "Zstd_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.23.0+0"

[[deps.LibGit2]]
deps = ["LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "PCRE2_jll", "Zlib_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.9.7+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "OpenSSL_jll", "Zlib_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.104+0"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.Libffi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c8da7e6a91781c41a863611c7e966098d783c57a"
registries = "General"
uuid = "e9f186c6-92d2-5b65-8a66-fee21dc1b490"
version = "3.4.7+0"

[[deps.Libglvnd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll"]
git-tree-sha1 = "7d92ef565f56395eaacab00a76578d234521abc4"
registries = "General"
uuid = "7e76a0d4-f3c7-5321-8279-8d96eeed0f29"
version = "1.7.2+0"

[[deps.Libiconv_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "a31ee5d986bf94461853b5b06edffa2b3c1ac9a3"
registries = "General"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.2"

[[deps.Libmount_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b8a91037379e1fd661e9b5ff3d7a770424b1f9f2"
registries = "General"
uuid = "4b2f31a3-9ecc-558c-b454-b3730dcb73e9"
version = "2.42.4+0"

[[deps.Libtiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LERC_jll", "Libdl", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "aebd334d06cee9f24cea70bd19a39749daf73881"
registries = "General"
uuid = "89763e89-9b03-5906-acba-b20f662cd828"
version = "4.7.3+0"

[[deps.Libuuid_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "9e887184f306b28dbfcff88cefbb0ec80f1aa9e0"
registries = "General"
uuid = "38a345b3-de98-5d2b-a5d3-14cd9215e700"
version = "2.42.4+0"

[[deps.LineSearches]]
deps = ["LinearAlgebra", "NLSolversBase", "NaNMath", "Printf"]
git-tree-sha1 = "a09a85e94e681def2446752cddaf9401a4d82b6d"
registries = "General"
uuid = "d3d80556-e9d4-5f37-9878-2ab0fcc64255"
version = "7.8.2"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.13.0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "52847246e86dd3dd88c39716748c57fd2bc43dce"
registries = "General"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "1.0.6"

    [deps.LogExpFunctions.extensions]
    LogExpFunctionsChainRulesCoreExt = "ChainRulesCore"
    LogExpFunctionsChangesOfVariablesExt = "ChangesOfVariables"
    LogExpFunctionsInverseFunctionsExt = "InverseFunctions"

    [deps.LogExpFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ChangesOfVariables = "9e997f8a-9a97-42d5-a9f1-ce6bfc15e2c0"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.MacroTools]]
git-tree-sha1 = "8411b920f59d8c0e5bab56748e0619275dc13bbb"
registries = "General"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.17"

[[deps.Makie]]
deps = ["Animations", "Base64", "CRC32c", "ColorBrewer", "ColorSchemes", "ColorTypes", "Colors", "ComputePipeline", "Contour", "Dates", "DelaunayTriangulation", "Distributions", "DocStringExtensions", "Downloads", "FFMPEG_jll", "FastInterpolations", "FileIO", "FilePaths", "FixedPointNumbers", "Format", "FreeType", "FreeTypeAbstraction", "GeometryBasics", "GridLayoutBase", "ImageBase", "ImageIO", "InteractiveUtils", "Interpolations", "IntervalSets", "InverseFunctions", "Isoband", "KernelDensity", "LaTeXStrings", "LinearAlgebra", "MacroTools", "Markdown", "MathTeXEngine", "Observables", "OffsetArrays", "PNGFiles", "Packing", "Pkg", "PlotUtils", "PolygonOps", "PrecompileTools", "Printf", "REPL", "Random", "RelocatableFolders", "Scratch", "ShaderAbstractions", "SignedDistanceFields", "SparseArrays", "Statistics", "StatsBase", "StatsFuns", "StructArrays", "TriplotBase", "UnicodeFun", "Unitful"]
git-tree-sha1 = "8ff1cd11162828e9f517e32d83b49d2af63391c6"
registries = "General"
uuid = "ee78f7c6-11fb-53f2-987a-cfe4a2b5a57a"
version = "0.24.17"

    [deps.Makie.extensions]
    MakieDynamicQuantitiesExt = "DynamicQuantities"

    [deps.Makie.weakdeps]
    DynamicQuantities = "06fc5a27-2a28-4c7c-a15d-362465fb6821"

[[deps.MappedArrays]]
git-tree-sha1 = "0ee4497a4e80dbd29c058fcee6493f5219556f40"
registries = "General"
uuid = "dbb5928d-eab1-5f90-85c2-b9b0edb7c900"
version = "0.4.3"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.MathTeXEngine]]
deps = ["AbstractTrees", "Automa", "DataStructures", "FreeTypeAbstraction", "GeometryBasics", "LaTeXStrings", "REPL", "RelocatableFolders", "UnicodeFun"]
git-tree-sha1 = "aa1078778be5a8e5259ff04fbc3d258b3e78d464"
registries = "General"
uuid = "0a4f8689-d25c-4efe-a92b-7142dfc1aa53"
version = "0.6.9"

[[deps.Missings]]
deps = ["DataAPI"]
git-tree-sha1 = "d9d20d6eb2a3290ba5c70a1c013b45305cc39c9e"
registries = "General"
uuid = "e1d29d7a-bbdc-5cf2-9ac0-f12de2c33e28"
version = "1.2.1"

[[deps.Mmap]]
uuid = "a63ad114-7e13-5084-954f-fe012c677804"
version = "1.11.0"

[[deps.MosaicViews]]
deps = ["MappedArrays", "OffsetArrays", "PaddedViews", "StackViews"]
git-tree-sha1 = "7b86a5d4d70a9f5cdf2dacb3cbe6d251d1a61dbe"
registries = "General"
uuid = "e94cdb99-869f-56ef-bcf0-1ae2bcbe0389"
version = "0.3.4"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2026.12.3"

[[deps.MuladdMacro]]
deps = ["PrecompileTools"]
git-tree-sha1 = "81e6a9b435b0559b8ef7b817181c2a2abe1bb24a"
registries = "General"
uuid = "46d2c3a1-f734-5fdb-9937-b9b9aeba4221"
version = "0.2.8"

[[deps.NLSolversBase]]
deps = ["ADTypes", "DifferentiationInterface", "FiniteDiff", "LinearAlgebra"]
git-tree-sha1 = "f96d38936d92d610318dec4d3b5ef37b0373c20f"
registries = "General"
uuid = "d41bc354-129a-5804-8e4c-c37616107c6c"
version = "8.0.1"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "d11a866698b49e2f1e7dd718621d0fb82e338b42"
registries = "General"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.2.0"
weakdeps = ["ChainRulesCore"]

    [deps.NaNMath.extensions]
    ChainRulesCoreExt = "ChainRulesCore"

[[deps.Netpbm]]
deps = ["FileIO", "ImageCore", "ImageMetadata"]
git-tree-sha1 = "d92b107dbb887293622df7697a2223f9f8176fcd"
registries = "General"
uuid = "f09324ee-3d7c-5217-9330-fc30815ba969"
version = "1.1.1"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.Observables]]
git-tree-sha1 = "551d007e8d27a8e08387f19b3a9a8631a58c7b71"
registries = "General"
uuid = "510215fc-4207-5dde-b226-833fc4488ee2"
version = "0.5.7"

[[deps.OffsetArrays]]
git-tree-sha1 = "750d0f2b5aac238d50dfee5f7a44fae3175a3305"
registries = "General"
uuid = "6fe1bfb0-de20-5000-8ca7-80f57d26f881"
version = "1.18.0"
weakdeps = ["Adapt"]

    [deps.OffsetArrays.extensions]
    OffsetArraysAdaptExt = "Adapt"

[[deps.Ogg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6aa4566bb7ae78498a5e68943863fa8b5231b59"
registries = "General"
uuid = "e7412a2a-1a6e-54c0-be00-318e2571c051"
version = "1.3.6+0"

[[deps.OpenBLASConsistentFPCSR_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "38a93f17e431141c6470bb67a88952a7c4f0e928"
registries = "General"
uuid = "6cdc7f73-28fd-5e50-80fb-958a8875b1af"
version = "0.3.34+0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.30+1"

[[deps.OpenEXR]]
deps = ["Colors", "FileIO", "OpenEXR_jll"]
git-tree-sha1 = "97db9e07fe2091882c765380ef58ec553074e9c7"
registries = "General"
uuid = "52e1d378-f018-4a11-a4be-720524705ac7"
version = "0.3.3"

[[deps.OpenEXR_jll]]
deps = ["Artifacts", "Imath_jll", "JLLWrappers", "Libdl", "OpenJPH_jll", "Zlib_jll", "Zstd_jll", "libdeflate_jll"]
git-tree-sha1 = "f830016dd5ff36dd0b70e57c5b1563cc8559b4db"
registries = "General"
uuid = "18a262bb-aa17-5467-a713-aee519bc75cb"
version = "3.5.5+0"

[[deps.OpenJPH_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libtiff_jll"]
git-tree-sha1 = "1b1f3cabb1130670812b848f4623d69d578ea805"
registries = "General"
uuid = "95196869-6d61-5868-8eee-c38c33804e0c"
version = "0.32.0+0"

[[deps.OpenLibm_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "05823500-19ac-5b8b-9628-191a04bc5112"
version = "0.8.7+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.10+0"

[[deps.OpenSpecFun_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1346c9208249809840c91b26703912dff463d335"
registries = "General"
uuid = "efe28fd5-8261-553b-a9e1-b2916fc3738e"
version = "0.5.6+0"

[[deps.Optim]]
deps = ["ADTypes", "EnumX", "FillArrays", "LineSearches", "LinearAlgebra", "NLSolversBase", "NaNMath", "PositiveFactorizations", "Printf", "SparseArrays", "Statistics"]
git-tree-sha1 = "81f338ad984b25bc82471db4d235e7b8bf21b8d6"
registries = "General"
uuid = "429524aa-4258-5aef-a3af-852621145aeb"
version = "2.3.2"

    [deps.Optim.extensions]
    OptimMOIExt = "MathOptInterface"

    [deps.Optim.weakdeps]
    MathOptInterface = "b8f27783-ece8-5eb3-8dc8-9495eed66fee"

[[deps.Opus_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e2bb57a313a74b8104064b7efd01406c0a50d2ff"
registries = "General"
uuid = "91d4177d-7536-5919-b921-800302f37372"
version = "1.6.1+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "b079a6affebde167dad8ffe0d670b53917fbcb68"
registries = "General"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "2.0.3"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.49.1+0"

[[deps.PDMats]]
deps = ["LinearAlgebra", "SparseArrays", "SuiteSparse"]
git-tree-sha1 = "123266c25174ef6c8d4718920abc206452cf8de6"
registries = "General"
uuid = "90014a1f-27ba-587c-ab20-58faa44d9150"
version = "0.11.41"
weakdeps = ["StatsBase"]

    [deps.PDMats.extensions]
    StatsBaseExt = "StatsBase"

[[deps.PNGFiles]]
deps = ["Base64", "CEnum", "ImageCore", "IndirectArrays", "OffsetArrays", "libpng_jll"]
git-tree-sha1 = "32b657a0d57c310a1a172bfc8c8cf68c5e674323"
registries = "General"
uuid = "f57f5aa1-a3ce-4bc8-8ab9-96f992907883"
version = "0.4.5"

[[deps.Packing]]
deps = ["GeometryBasics"]
git-tree-sha1 = "bc5bf2ea3d5351edf285a06b0016788a121ce92c"
registries = "General"
uuid = "19eb6ba3-879d-56ad-ad62-d5c202156566"
version = "0.5.1"

[[deps.PaddedViews]]
deps = ["OffsetArrays"]
git-tree-sha1 = "0fac6313486baae819364c52b4f483450a9d793f"
registries = "General"
uuid = "5432bcbf-9aad-5242-b902-cca2824c8663"
version = "0.5.12"

[[deps.Pango_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "FriBidi_jll", "Glib_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6c490af1fdadf975983184d5d6d6daea61acd830"
registries = "General"
uuid = "36c8627f-9965-5494-a995-c6b170f724f3"
version = "1.58.3+0"

[[deps.Parsers]]
deps = ["Dates", "PrecompileTools"]
git-tree-sha1 = "e5ae52d1f4f19a9591d615cb0f1ef8d415b40933"
registries = "General"
uuid = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
version = "3.0.6"

[[deps.Pixman_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LLVMOpenMP_jll", "Libdl"]
git-tree-sha1 = "e4a6721aa89e62e5d4217c0b21bd714263779dda"
registries = "General"
uuid = "30392449-352a-5448-841d-b1acce4e97dc"
version = "0.46.4+0"

[[deps.Pkg]]
deps = ["Artifacts", "Dates", "Downloads", "FileWatching", "LibGit2", "Libdl", "Logging", "Markdown", "Printf", "Random", "SHA", "TOML", "Tar", "UUIDs", "Zstd_jll", "p7zip_jll"]
uuid = "44cfe95a-1eb2-52ea-b672-e2afdf69b78f"
version = "1.13.0"
weakdeps = ["REPL"]

    [deps.Pkg.extensions]
    REPLExt = "REPL"

[[deps.PkgVersion]]
deps = ["TOML"]
git-tree-sha1 = "beee5793d3b7d70905b851ab46342ea13f4a2e5f"
registries = "General"
uuid = "eebad327-c553-4316-9ea0-9fa01ccd7688"
version = "0.3.4"

[[deps.PlotUtils]]
deps = ["ColorSchemes", "Colors", "Dates", "PrecompileTools", "Printf", "Reexport", "Statistics"]
git-tree-sha1 = "ddcc36fd83fb4cd459a53c891981697bde0d3de6"
registries = "General"
uuid = "995b91a9-d308-5afd-9ec6-746e21dbc043"
version = "1.5.1"

[[deps.PolygonOps]]
git-tree-sha1 = "77b3d3605fc1cd0b42d95eba87dfcd2bf67d5ff6"
registries = "General"
uuid = "647866c9-e3ac-4575-94e7-e3d426903924"
version = "0.1.2"

[[deps.PooledArrays]]
deps = ["DataAPI", "Future"]
git-tree-sha1 = "36d8b4b899628fb92c2749eb488d884a926614d3"
registries = "General"
uuid = "2dfb63ee-cc39-5dd5-95bd-886bf059d720"
version = "1.4.3"

[[deps.PositiveFactorizations]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "17275485f373e6673f7e7f97051f703ed5b15b20"
registries = "General"
uuid = "85a6dd25-e78a-55b7-8502-1745935b8125"
version = "0.2.4"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "1e697ad6f68af89cd3651bbe9b4a7b5d800adf5a"
registries = "General"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.4.0"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "aef1987d90dcc2e2cbd919ad10b2d25bcce4f418"
registries = "General"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.6.1"

[[deps.PrettyTables]]
deps = ["Crayons", "LaTeXStrings", "Markdown", "PrecompileTools", "Printf", "REPL", "Reexport", "StringManipulation", "StyledStrings", "Tables"]
git-tree-sha1 = "eeac4c9337f876c3c32b8da732141953567f57c9"
registries = "General"
uuid = "08abe8d2-0d0c-5749-adfa-8a2ac140af0d"
version = "3.5.1"

    [deps.PrettyTables.extensions]
    PrettyTablesExcelExt = "XLSX"
    PrettyTablesTypstryExt = "Typstry"
    PrettyTablesWriteDocxExt = "WriteDocx"

    [deps.PrettyTables.weakdeps]
    Typstry = "f0ed7684-a786-439e-b1e3-3b82803b501e"
    WriteDocx = "d049ceea-54ee-41d7-a26f-ba29db3b6599"
    XLSX = "fdbf4ff8-1666-58a4-91e7-1b58723a45e0"

[[deps.Primes]]
deps = ["IntegerMathUtils"]
git-tree-sha1 = "25cdd1d20cd005b52fc12cb6be3f75faaf59bb9b"
registries = "General"
uuid = "27ebfcd6-29c5-5fa9-bf4b-fb8fc14df3ae"
version = "0.5.7"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.ProgressMeter]]
deps = ["Printf"]
git-tree-sha1 = "ce5ba3edfdeba107a721748d53b5f5887f415853"
registries = "General"
uuid = "92933f4c-e287-5a05-a399-4b506db050ca"
version = "1.13.0"

    [deps.ProgressMeter.extensions]
    ProgressMeterDistributedExt = "Distributed"
    ProgressMeterIJuliaExt = "IJulia"

    [deps.ProgressMeter.weakdeps]
    Distributed = "8ba89e20-285c-5b6f-9357-94700520ee1b"
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"

[[deps.PtrArrays]]
git-tree-sha1 = "4fbbafbc6251b883f4d2705356f3641f3652a7fe"
registries = "General"
uuid = "43287f4e-b6f4-7ad1-bb20-aadabca52c3d"
version = "1.4.0"

[[deps.QOI]]
deps = ["ColorTypes", "FileIO", "FixedPointNumbers"]
git-tree-sha1 = "dd58036d3b9b072a1ad7c911b5da397862f8aa63"
registries = "General"
uuid = "4b34888f-f399-49d4-9bb3-47ed5cae4e65"
version = "1.0.3"

[[deps.QuadGK]]
deps = ["DataStructures", "LinearAlgebra"]
git-tree-sha1 = "5e8e8b0ab68215d7a2b14b9921a946fee794749e"
registries = "General"
uuid = "1fd47b50-473d-5c70-9696-f719f8f3bcdc"
version = "2.11.3"

    [deps.QuadGK.extensions]
    QuadGKEnzymeExt = "Enzyme"

    [deps.QuadGK.weakdeps]
    Enzyme = "7da242da-08ed-463a-9acd-ee780be4f1d9"

[[deps.REPL]]
deps = ["Base64", "Dates", "FileWatching", "InteractiveUtils", "JuliaSyntaxHighlighting", "Markdown", "Sockets", "StyledStrings", "Unicode"]
uuid = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.RangeArrays]]
git-tree-sha1 = "b9039e93773ddcfc828f12aadf7115b4b4d225f5"
registries = "General"
uuid = "b3c3ace0-ae52-54e7-9d0b-2c1406fd6b9d"
version = "0.3.2"

[[deps.Ratios]]
deps = ["Requires"]
git-tree-sha1 = "1342a47bf3260ee108163042310d26f2be5ec90b"
registries = "General"
uuid = "c84ed2f1-dad5-54f0-aa8e-dbefe2724439"
version = "0.4.5"
weakdeps = ["FixedPointNumbers"]

    [deps.Ratios.extensions]
    RatiosFixedPointNumbersExt = "FixedPointNumbers"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
registries = "General"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.RelocatableFolders]]
deps = ["SHA", "Scratch"]
git-tree-sha1 = "ffdaf70d81cf6ff22c2b6e733c900c3321cab864"
registries = "General"
uuid = "05181044-ff0b-4ac5-8273-598c1e38db00"
version = "1.0.1"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
registries = "General"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.Rmath]]
deps = ["Random", "Rmath_jll"]
git-tree-sha1 = "5b3d50eb374cea306873b371d3f8d3915a018f0b"
registries = "General"
uuid = "79098fc4-a85e-5d69-aa6a-4863f24498fa"
version = "0.9.0"

[[deps.Rmath_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6d40b2fe70437b01397d2a4d5b020008da4e7019"
registries = "General"
uuid = "f50d1b31-88e8-58de-be2c-1cc44531875f"
version = "0.5.2+0"

[[deps.Roots]]
deps = ["Accessors", "CommonSolve", "Printf"]
git-tree-sha1 = "81bca0c354cad72c2f6ddf6c57ef7f968ee2e80f"
registries = "General"
uuid = "f2b01f46-fcfa-551c-844a-d8ac1e96c665"
version = "3.0.18"

    [deps.Roots.extensions]
    RootsChainRulesCoreExt = "ChainRulesCore"
    RootsForwardDiffExt = "ForwardDiff"
    RootsIntervalRootFindingExt = "IntervalRootFinding"
    RootsSymPyExt = "SymPy"
    RootsSymPyPythonCallExt = "SymPyPythonCall"
    RootsUnitfulExt = "Unitful"

    [deps.Roots.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    IntervalRootFinding = "d2bf35a9-74e0-55ec-b149-d360ff49b807"
    SymPy = "24249f21-da20-56a4-8eb1-6a02cf4ae2e6"
    SymPyPythonCall = "bc8888f7-b21e-4b7c-a06a-5d9c9496438c"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.RoundingEmulator]]
git-tree-sha1 = "cbc2829132f8f893f865312d6c738abf8ffca5ab"
registries = "General"
uuid = "5eaf0fd0-dfba-4ccb-bf02-d820a40db705"
version = "0.2.2"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "1.0.0"

[[deps.SIMD]]
deps = ["PrecompileTools"]
git-tree-sha1 = "1c56173c95e282e9d4150d66b0d43479e44367ad"
registries = "General"
uuid = "fdea26ae-647d-5447-a871-4b548cad5224"
version = "3.10.1"

[[deps.ScopedValues]]
deps = ["HashArrayMappedTries", "Logging"]
git-tree-sha1 = "67a144433c4ce877ee6d1ada69a124d6b1ecf7be"
registries = "General"
uuid = "7e506255-f358-4e82-b7e4-beb19740aa63"
version = "1.6.2"

[[deps.Scratch]]
deps = ["Dates"]
git-tree-sha1 = "9b81b8393e50b7d4e6d0a9f14e192294d3b7c109"
registries = "General"
uuid = "6c6a2e73-6563-6170-7368-637461726353"
version = "1.3.0"

[[deps.SentinelArrays]]
deps = ["Dates", "Random"]
git-tree-sha1 = "4910c2c2f334d74735b7a8fd02f837ead352576a"
registries = "General"
uuid = "91c51154-3ec4-41a3-a24f-3f23e20d615c"
version = "1.4.11"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Setfield]]
deps = ["ConstructionBase", "Future", "MacroTools", "StaticArraysCore"]
git-tree-sha1 = "89880a2cca5cabc68c9023f58e544beda1d2fc1f"
registries = "General"
uuid = "efcf1570-3423-57d1-acb7-fd33fddbac46"
version = "1.2.0"

[[deps.ShaderAbstractions]]
deps = ["ColorTypes", "FixedPointNumbers", "GeometryBasics", "LinearAlgebra", "Observables", "StaticArrays"]
git-tree-sha1 = "abc9b6d2b0f87775335cb901ef8068073832cd5c"
registries = "General"
uuid = "65257c39-d410-5151-9873-9b3e5be5013e"
version = "0.5.2"

[[deps.SharedArrays]]
deps = ["Distributed", "Mmap", "Random", "Serialization"]
uuid = "1a1011a3-84de-559e-8e89-a11a2f7dc383"
version = "1.11.0"

[[deps.ShiftedArrays]]
git-tree-sha1 = "503688b59397b3307443af35cd953a13e8005c16"
registries = "General"
uuid = "1277b4bf-5013-50f5-be3d-901d8477a67a"
version = "2.0.0"

[[deps.SignedDistanceFields]]
deps = ["Statistics"]
git-tree-sha1 = "3949ad92e1c9d2ff0cd4a1317d5ecbba682f4b92"
registries = "General"
uuid = "73760f76-fbc4-59ce-8f25-708e95d2df96"
version = "0.4.1"

[[deps.SimpleTraits]]
deps = ["InteractiveUtils", "MacroTools"]
git-tree-sha1 = "7ddb0b49c109481b046972c0e4ab02b2127d6a75"
registries = "General"
uuid = "699a6c99-e7fa-54fc-8d76-47d257e15c1d"
version = "0.9.6"

[[deps.Sixel]]
deps = ["Dates", "FileIO", "ImageCore", "IndirectArrays", "OffsetArrays", "REPL", "libsixel_jll"]
git-tree-sha1 = "d5cc0d293be7ec08616e7940b37d7463cbb05732"
registries = "General"
uuid = "45858cf5-a6b0-47a3-bbea-62219f50df47"
version = "0.1.7"

[[deps.Sockets]]
uuid = "6462fe0b-24de-5631-8697-dd941f90decc"
version = "1.11.0"

[[deps.SortingAlgorithms]]
deps = ["DataStructures"]
git-tree-sha1 = "13cd91cc9be159e3f4d95b857fa2aa383b53772a"
registries = "General"
uuid = "a2af1166-a08f-5f64-846c-94a0d3cef48c"
version = "1.2.3"

[[deps.SparseArrays]]
deps = ["Libdl", "LinearAlgebra", "Random", "Serialization", "SuiteSparse_jll"]
uuid = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
version = "1.13.0"

[[deps.SpecialFunctions]]
deps = ["IrrationalConstants", "LogExpFunctions", "OpenLibm_jll", "OpenSpecFun_jll"]
git-tree-sha1 = "d1a08b3cb5d1470a2b6dc98ba644f1436d5a740f"
registries = "General"
uuid = "276daf66-3868-5448-9aa4-cd146d93841b"
version = "2.9.2"
weakdeps = ["ChainRulesCore"]

    [deps.SpecialFunctions.extensions]
    SpecialFunctionsChainRulesCoreExt = "ChainRulesCore"

[[deps.StackViews]]
deps = ["OffsetArrays"]
git-tree-sha1 = "be1cf4eb0ac528d96f5115b4ed80c26a8d8ae621"
registries = "General"
uuid = "cae243ae-269e-4f55-b966-ac2d0dc13c15"
version = "0.1.2"

[[deps.StaticArrays]]
deps = ["LinearAlgebra", "PrecompileTools", "Random", "StaticArraysCore"]
git-tree-sha1 = "e2d2ac3446375f17ddd340b197c2ea9fffbb6daa"
registries = "General"
uuid = "90137ffa-7385-5640-81b9-e52037218182"
version = "1.9.26"
weakdeps = ["ChainRulesCore", "Statistics"]

    [deps.StaticArrays.extensions]
    StaticArraysChainRulesCoreExt = "ChainRulesCore"
    StaticArraysStatisticsExt = "Statistics"

[[deps.StaticArraysCore]]
git-tree-sha1 = "bf7e2d0d9ed9ac2a652fd598c0f784910cc759f2"
registries = "General"
uuid = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
version = "1.4.5"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
registries = "General"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"
weakdeps = ["SparseArrays"]

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

[[deps.StatsAPI]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "178ed29fd5b2a2cfc3bd31c13375ae925623ff36"
registries = "General"
uuid = "82ae8749-77ed-4fe6-ae5f-f523153014b0"
version = "1.8.0"

[[deps.StatsBase]]
deps = ["AliasTables", "DataAPI", "DataStructures", "IrrationalConstants", "LinearAlgebra", "LogExpFunctions", "Missings", "Printf", "Random", "SortingAlgorithms", "SparseArrays", "Statistics", "StatsAPI"]
git-tree-sha1 = "85faad09701372d7cbd37f3d1acdc06986d495dc"
registries = "General"
uuid = "2913bbd2-ae8a-5f71-8c99-4fb6c76f3a91"
version = "0.34.14"

[[deps.StatsFuns]]
deps = ["HypergeometricFunctions", "IrrationalConstants", "LogExpFunctions", "Reexport", "Rmath", "SpecialFunctions"]
git-tree-sha1 = "8e2409a154c54afbd3d1a0c1da97d5e7e4397f26"
registries = "General"
uuid = "4c63d2b9-4356-54db-8cca-17b64c39e42c"
version = "2.3.1"
weakdeps = ["ChainRulesCore", "InverseFunctions"]

    [deps.StatsFuns.extensions]
    ChainRulesCoreExt = "ChainRulesCore"
    InverseFunctionsExt = "InverseFunctions"

[[deps.StatsModels]]
deps = ["DataAPI", "DataStructures", "LinearAlgebra", "Printf", "REPL", "ShiftedArrays", "SparseArrays", "StatsAPI", "StatsBase", "StatsFuns", "Tables"]
git-tree-sha1 = "0db41c4e0d9f3fa195395a6401a8290752c9cd3d"
registries = "General"
uuid = "3eaba693-59b7-5ba5-a881-562e759f1c8d"
version = "0.7.10"

[[deps.StringManipulation]]
deps = ["PrecompileTools", "StyledStrings"]
git-tree-sha1 = "9e3a02d73a8f0a9be04e677dbef758aab40f8bea"
registries = "General"
uuid = "892a3eda-7b42-436c-8928-eab12a02cf0e"
version = "0.6.1"

[[deps.StructArrays]]
deps = ["ConstructionBase", "DataAPI", "Tables"]
git-tree-sha1 = "991e1707f2480103934b68046f0f6d826b744e7e"
registries = "General"
uuid = "09ab397b-f2b6-538f-b94a-2f83cf4a842a"
version = "0.7.5"

    [deps.StructArrays.extensions]
    AdaptExt = "Adapt"
    GPUArraysCoreExt = "GPUArraysCore"
    KernelAbstractionsExt = "KernelAbstractions"
    LinearAlgebraExt = "LinearAlgebra"
    SparseArraysExt = "SparseArrays"
    StaticArraysExt = "StaticArrays"

    [deps.StructArrays.weakdeps]
    Adapt = "79e6a3ab-5dfb-504d-930d-738a2a938a0e"
    GPUArraysCore = "46192b85-c4d5-4398-a991-12ede77f4527"
    KernelAbstractions = "63c18a36-062a-441e-b654-da1e3ab1ce7c"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"

[[deps.StructUtils]]
deps = ["Dates", "UUIDs"]
git-tree-sha1 = "d9cfc07e1d1a8985aa9d03870d642b5d7ab2cf33"
registries = "General"
uuid = "ec057cc2-7a8d-4b58-b3b3-92acb9f63b42"
version = "2.12.1"

    [deps.StructUtils.extensions]
    StructUtilsDBInterfaceExt = ["DBInterface", "Tables"]
    StructUtilsDataFramesExt = ["DataFrames"]
    StructUtilsLazilyInitializedFieldsExt = ["LazilyInitializedFields"]
    StructUtilsMeasurementsExt = ["Measurements"]
    StructUtilsStaticArraysCoreExt = ["StaticArraysCore"]
    StructUtilsTablesExt = ["Tables"]

    [deps.StructUtils.weakdeps]
    DBInterface = "a10d1c49-ce27-4219-8d33-6db1a4562965"
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    LazilyInitializedFields = "0e77f7df-68c5-4e49-93ce-4cd80f5598bf"
    Measurements = "eff96d63-e80a-5855-80a2-b1b0885c5ab7"
    StaticArraysCore = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
    Tables = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.SuiteSparse]]
deps = ["Libdl", "LinearAlgebra", "Serialization", "SparseArrays"]
uuid = "4607b0f0-06f3-5cda-b6b1-a6196a1729e9"

[[deps.SuiteSparse_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "libblastrampoline_jll"]
uuid = "bea87d4a-7f5b-5778-9afe-8cc45184846c"
version = "7.10.1+0"

[[deps.Survival]]
deps = ["Compat", "Distributions", "LinearAlgebra", "NLSolversBase", "Optim", "StatsAPI", "StatsBase", "StatsModels", "Tables"]
git-tree-sha1 = "f6cfedf983ef3de01310d34c1c0a267e658c0da3"
registries = "General"
uuid = "8a913413-2070-5976-9d4c-2b364fdc2f7f"
version = "0.3.3"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.TableTraits]]
deps = ["IteratorInterfaceExtensions"]
git-tree-sha1 = "c06b2f539df1c6efa794486abfb6ed2022561a39"
registries = "General"
uuid = "3783bdb8-4a98-5b6b-af9a-565f29a5fe9c"
version = "1.0.1"

[[deps.Tables]]
deps = ["DataAPI", "DataValueInterfaces", "IteratorInterfaceExtensions", "OrderedCollections", "TableTraits"]
git-tree-sha1 = "a94d9bdda1b7bed0046cea645639ab3f62196fac"
registries = "General"
uuid = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"
version = "1.14.0"

[[deps.Tar]]
deps = ["ArgTools", "SHA"]
uuid = "a4e569a6-e804-4fa4-b0f3-eef7a1d5b13e"
version = "1.10.0"

[[deps.TensorCore]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "1feb45f88d133a655e001435632f019a9a1bcdb6"
registries = "General"
uuid = "62fd8b95-f654-4bbd-a8a5-9c27f68ccd50"
version = "0.1.1"

[[deps.TiffImages]]
deps = ["CodecZstd", "ColorTypes", "DataStructures", "DocStringExtensions", "FileIO", "FixedPointNumbers", "IndirectArrays", "Inflate", "Mmap", "OffsetArrays", "PkgVersion", "PrecompileTools", "ProgressMeter", "SIMD", "UUIDs"]
git-tree-sha1 = "caba7c595e8a8c4e9fb72c9b08c14f7a131b7a58"
registries = "General"
uuid = "731e570b-9d59-4bfa-96dc-6df516fadf69"
version = "0.11.10"

[[deps.TranscodingStreams]]
git-tree-sha1 = "0c45878dcfdcfa8480052b6ab162cdd138781742"
registries = "General"
uuid = "3bb67fe8-82b1-5028-8e26-92a6c54297fa"
version = "0.11.3"

[[deps.TriplotBase]]
git-tree-sha1 = "4d4ed7f294cda19382ff7de4c137d24d16adc89b"
registries = "General"
uuid = "981d1d27-644d-49a2-9326-4793e63143c3"
version = "0.1.0"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.UnicodeFun]]
deps = ["REPL"]
git-tree-sha1 = "53915e50200959667e78a92a418594b428dffddf"
registries = "General"
uuid = "1cfade01-22cf-5700-b092-accc4b62d6e1"
version = "0.4.1"

[[deps.Unitful]]
deps = ["Dates", "LinearAlgebra", "Random"]
git-tree-sha1 = "1f0f9f401753701a7e4113b5056ca38d33875b55"
registries = "General"
uuid = "1986cc42-f94f-5a68-af5c-568840ba703d"
version = "1.29.0"

    [deps.Unitful.extensions]
    ConstructionBaseUnitfulExt = "ConstructionBase"
    ForwardDiffExt = "ForwardDiff"
    InverseFunctionsUnitfulExt = "InverseFunctions"
    LatexifyExt = ["Latexify", "LaTeXStrings"]
    NaNMathExt = "NaNMath"
    PrintfExt = "Printf"

    [deps.Unitful.weakdeps]
    ConstructionBase = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"
    LaTeXStrings = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
    Latexify = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
    NaNMath = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
    Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"

[[deps.WebP]]
deps = ["CEnum", "ColorTypes", "FileIO", "FixedPointNumbers", "ImageCore", "libwebp_jll"]
git-tree-sha1 = "aa1ca3c47f119fbdae8770c29820e5e6119b83f2"
registries = "General"
uuid = "e3aaa7dc-3e4b-44e0-be63-ffb868ccd7c1"
version = "0.1.3"

[[deps.WoodburyMatrices]]
deps = ["LinearAlgebra", "SparseArrays"]
git-tree-sha1 = "248a7031b3da79a127f14e5dc5f417e26f9f6db7"
registries = "General"
uuid = "efce3f68-66dc-5838-9240-27a6d6f5f9b6"
version = "1.1.0"

[[deps.XZ_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "fa1ee5ad9fa54c034e5b076efb2040a271bfd891"
registries = "General"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.5+0"

[[deps.Xorg_libX11_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xtrans_jll"]
git-tree-sha1 = "e975c358830aa5e4b102417c6a966d2a0bdc1940"
registries = "General"
uuid = "4f6342f7-b3d2-589e-9d20-edeb45f2b2bc"
version = "1.8.14+1"

[[deps.Xorg_libXau_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "aa1261ebbac3ccc8d16558ae6799524c450ed16b"
registries = "General"
uuid = "0c0b7dd1-d40b-584c-a123-a41640f87eec"
version = "1.0.13+0"

[[deps.Xorg_libXdmcp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "52858d64353db33a56e13c341d7bf44cd0d7b309"
registries = "General"
uuid = "a3789734-cfe1-5b06-b2d0-1dd0d9d62d05"
version = "1.1.6+0"

[[deps.Xorg_libXext_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "1a4a26870bf1e5d26cd585e38038d399d7e65706"
registries = "General"
uuid = "1082639a-0dae-5f34-9b06-72781eeb8cb3"
version = "1.3.8+0"

[[deps.Xorg_libXfixes_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "75e00946e43621e09d431d9b95818ee751e6b2ef"
registries = "General"
uuid = "d091e8ba-531a-589c-9de9-94069b037ed8"
version = "6.0.2+0"

[[deps.Xorg_libXrender_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "a54cf54677c9f6eac0d97e9d757c233b56bc21b9"
registries = "General"
uuid = "ea2f1a96-1ddc-540d-b46f-429655e07cfa"
version = "0.9.13+0"

[[deps.Xorg_libpciaccess_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "7d187cdd221c689cdac5021493600f0d4646a2bf"
registries = "General"
uuid = "a65dc6b1-eb27-53a1-bb3e-dea574b5389e"
version = "0.19.1+0"

[[deps.Xorg_libxcb_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXau_jll", "Xorg_libXdmcp_jll"]
git-tree-sha1 = "bfcaf7ec088eaba362093393fe11aa141fa15422"
registries = "General"
uuid = "c7cfdc94-dc32-55de-ac96-5a1b8d977c5b"
version = "1.17.1+0"

[[deps.Xorg_xtrans_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a63799ff68005991f9d9491b6e95bd3478d783cb"
registries = "General"
uuid = "c5fb5394-a638-5e4d-96e5-b29de1b5cf10"
version = "1.6.0+0"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.4.0+0"

[[deps.Zstd_jll]]
deps = ["CompilerSupportLibraries_jll", "Libdl"]
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.6.0+1"

[[deps.isoband_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "802a93f12846faa41241459edbbd943e0789a4b3"
registries = "General"
uuid = "9a68df92-36a6-505f-a73e-abb412b6bfb4"
version = "0.2.4+0"

[[deps.libaom_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "21e05cef1411bfe6b22a1ca8cbdc64a297d4b447"
registries = "General"
uuid = "a4ae2306-e953-59d6-aa16-d00cac43593b"
version = "3.15.3+0"

[[deps.libass_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "cb007192783c56d8249db4cf0e3495001edfe414"
registries = "General"
uuid = "0ac62f75-1d6f-5e53-bd7c-93b484bb37c0"
version = "0.17.5+0"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.libdeflate_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "00a314f4499ea80a63b8d55f3c9576631f7e6904"
registries = "General"
uuid = "46979653-d7f6-5232-b59e-dd310c4598de"
version = "1.27.0+0"

[[deps.libdrm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libpciaccess_jll"]
git-tree-sha1 = "28e57478e8a160d346a19c28b3fffb9273bcc9c2"
registries = "General"
uuid = "8e53e030-5e6c-5a89-a30b-be5b7263a166"
version = "2.4.134+0"

[[deps.libfdk_aac_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "f4b5792967cc898b39fe56ef7c93e0075d2027f4"
registries = "General"
uuid = "f638f0a6-7fb0-5443-88ba-1cc74229b280"
version = "3.0.0+0"

[[deps.libpng_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "1fcd6cf05d23adab0b5ffc496d020537215751dc"
registries = "General"
uuid = "b53b4c65-9356-5827-b1ea-8c7a1a84506f"
version = "1.6.59+1"

[[deps.libsixel_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "libpng_jll"]
git-tree-sha1 = "e067c8bae65bb40866552296a2d5b4dc65b8928f"
registries = "General"
uuid = "075b6546-f08a-558a-be8f-8157d0f608a5"
version = "1.80.702+0"

[[deps.libva_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll", "Xorg_libXfixes_jll", "libdrm_jll"]
git-tree-sha1 = "21cbc8fc2ac0bb182ed461e556d9c062ae6a3164"
registries = "General"
uuid = "9a156e7d-b971-5f62-b2c9-67348b8fb97c"
version = "2.24.1+0"

[[deps.libvorbis_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Ogg_jll"]
git-tree-sha1 = "11e1772e7f3cc987e9d3de991dd4f6b2602663a5"
registries = "General"
uuid = "f27f6e37-5d2b-51aa-960f-b287f2bc3b7a"
version = "1.3.8+0"

[[deps.libwebp_jll]]
deps = ["Artifacts", "Giflib_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libglvnd_jll", "Libtiff_jll", "libpng_jll"]
git-tree-sha1 = "52d3b9475133c3bc8c0a7f90f18bfc8cdb5a443a"
registries = "General"
uuid = "c5f90fcd-3b7e-5836-afba-fc50a0988cb2"
version = "1.6.1+0"

[[deps.mpg123_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "6ba307937e0ec95521aeea5492083e0e7b8fa5c1"
registries = "General"
uuid = "3205ef68-7822-558b-ad0d-1b4740f12437"
version = "1.34.0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.70.0+0"

[[deps.p7zip_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "3f19e933-33d8-53b3-aaab-bd5110c3b7a0"
version = "17.8.5+0"

[[deps.x264_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "259b60b03674ab6a9eb638ec31b8705762c4c31d"
registries = "General"
uuid = "1270edf5-f2f9-52d2-97e9-ab00b5d0237a"
version = "10165.0.0+0"

[[deps.x265_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "2157099b8ffffc130d5ebc67d38ea501b6101f97"
registries = "General"
uuid = "dfaa095f-4041-5dcd-9319-2fabd8486b76"
version = "4.2.0+0"

[registries.General]
url = "https://github.com/JuliaRegistries/General.git"
uuid = "23338594-aafe-5451-b93e-139f81909106"
"""

# ╔═╡ Cell order:
# ╠═8bd4f390-591f-11ec-0b66-6585ca602deb
# ╟─bc031ef8-6fa2-4feb-a354-000960395686
# ╟─57f02e06-8c3c-4f3b-9d74-a15f3ade8d30
# ╟─f4654a59-9bd9-4e28-a12b-e9c3944312f5
# ╟─d4d9249a-44a3-40b6-8320-5995ea38144c
# ╠═42a1f4cb-c069-4509-b8a8-d86084d34a8c
# ╟─30e25a58-ca5a-4689-b4ad-9c8dd3404874
# ╠═c6d3e850-f055-44f2-9bce-8ea9aa44be9d
# ╟─94c47039-5590-4983-9ea3-9e1a649eda3b
# ╠═8c251554-84cc-41a0-bd0c-e9b7764bf4e2
# ╠═a5996970-3fab-426b-8c93-b3681d693ac1
# ╟─ccc630b9-9ba1-4718-a56c-f47adb9eaf23
# ╟─0e96cb1f-4f0e-431c-8af5-e8601b007f42
# ╟─9e00b855-f121-4d4f-8628-6675a1504423
# ╟─90da80f0-331e-4454-b794-6dae4b8fa55d
# ╟─3ebf4244-7fb9-447e-b7c8-3cda3c13eb28
# ╠═dd668995-e228-4594-bbd1-6c2de06f813b
# ╟─6a40da74-240c-4e48-b0a4-bd66032ff413
# ╠═626b1aec-dc29-41a6-bd05-dbde0dc35197
# ╠═469122ba-8d0a-4fd5-a229-19b3fcbbcddf
# ╟─69e0cfa4-b7fe-4deb-a58e-29a7c1604476
# ╠═cf40c9e9-2e30-4c6e-a9fb-0f41ef6f7eee
# ╠═ba918073-37c5-4c1e-a1ee-a13e5abba016
# ╟─be48860b-7bf5-4b2d-a321-816b56f68c29
# ╠═eadaf88b-3bf4-4f21-ad41-795c16e6f575
# ╟─fe43f5bd-c87e-45a6-85bf-80cbac325a5a
# ╟─6563d924-50b9-4061-aff4-3d2e084f15aa
# ╠═7beff106-7c92-4933-8e2a-feeb7289b077
# ╟─40f30498-167a-4fe1-a4f9-c472e64f6440
# ╠═f3e8add7-0a84-4612-97fd-c1e4202eed3a
# ╟─07d2b2e5-91e4-41fb-bc3e-22a030da0818
# ╟─220c6b36-a68c-42c1-9ed9-4b2d71ea32e5
# ╟─39a1fda2-4cba-47a0-bbd2-8649520447d3
# ╟─3c405502-18e2-44a9-a965-46e2ffe09a9b
# ╟─b33b1324-8e87-4f02-9f4a-468d77b45f57
# ╠═40f21712-5289-4ddc-a4fe-e54c86db2f2a
# ╟─c6a165fe-23e0-4780-9fc1-dd9a97fba51c
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
