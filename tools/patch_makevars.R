# Run by configure / configure.win right after rstantools::rstan_config().
#
# RcppEigen >= 0.5 bundles Eigen 5, whose vectorized assignment paths call
# evaluator<T>::packetSegment(). Stan Math's evaluator for stan::math::Holder
# (stan/math/prim/meta/holder.hpp) does not define packetSegment(), so when the
# compiler emits wide packets (e.g. AVX via -march=native) the Stan code fails
# to compile with "has no member named 'packetSegment'".
#
# Until StanHeaders provides that member, compile with EIGEN_DONT_VECTORIZE.
# The check is done against the installed headers, so the flag is only added
# when the incompatibility is actually present and disappears once StanHeaders
# is fixed.

header_has <- function(pkg, path, pattern) {
	f <- system.file("include", path, package = pkg)
	nzchar(f) && any(grepl(pattern, readLines(f, warn = FALSE), fixed = TRUE))
}

eigen_needs <- header_has("RcppEigen", "Eigen/src/Core/CoreEvaluators.h", "packetSegment")
holder_has  <- header_has("StanHeaders", "stan/math/prim/meta/holder.hpp", "packetSegment")

mkv <- file.path("src", if (.Platform$OS.type == "windows") "Makevars.win" else "Makevars")
flag <- "-DEIGEN_DONT_VECTORIZE"

if (eigen_needs && !holder_has && file.exists(mkv)) {
	x <- readLines(mkv)
	i <- grep("^PKG_CPPFLAGS", x)
	if (length(i) == 1L && !grepl(flag, x[i], fixed = TRUE)) {
		x[i] <- paste(x[i], flag)
		writeLines(x, mkv)
		message("rmdcev: added ", flag, " to ", mkv,
			" (Eigen 5 / Stan Math Holder packetSegment incompatibility)")
	}
}
