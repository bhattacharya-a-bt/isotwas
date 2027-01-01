rblasso <-
function(s, m, om, nlam, n, B0=NULL, soft=NULL, objective=0, tol=1e-5, maxit=500, quiet=TRUE)
{
  # blasso() trusts the sizes it is given, and matrix() would recycle
  if(!is.matrix(s) || !is.matrix(om)) stop("rblasso: s and om must be matrices")
  p = nrow(s)
  q = nrow(om)
  dbl = function(x, nr, nc) {
    if (!is.numeric(x) || length(x) != as.numeric(nr) * nc ||
        (is.matrix(x) && any(dim(x) != c(nr, nc)))) {
      stop("rblasso: inputs have inconsistent dimensions or types", call. = FALSE)
    }
    if (is.matrix(x) && is.double(x)) x else matrix(as.double(x), nr, nc)
  }
  s = dbl(s, p, p)
  om = dbl(om, q, q)
  m = dbl(m, p, q)
  nlam = if (length(nlam) == 1) matrix(dbl(nlam, 1, 1), p, q) else dbl(nlam, p, q)
  if(!all(is.finite(nlam) & nlam >= 0)) stop("rblasso: nlam must be finite and nonnegative")
  B0 = if (is.null(B0)) matrix(0, p, q) else unname(dbl(B0, p, q))
  for (x in list(n, tol, maxit, objective)) {
    if (!is.finite(dbl(x, 1, 1))) stop("rblasso: n, tol, maxit and objective must be finite")
  }

  # Without a supplied soft vector, the compiled solver in src/mrce-fast.c
  # reproduces blasso() at a fraction of the cost (see that file)
  if(is.null(soft) && !isTRUE(getOption("isotwas.mrce_reference", FALSE))) {
    fit = .Call("isotwas_blasso_fast", B0, s, m, om, nlam,
                as.double(n), as.double(tol), as.integer(maxit),
                PACKAGE = "isotwas")
    return(list(B=fit$B, obj=objective + fit$obj, iterations=fit$iterations))
  }

  # Compute soft-thresholding vector from current B0 if not provided.
  # blasso() never updates an entry's soft value when that entry changes, so
  # soft[r,c] must leave out B[r,c]'s own term: M - S B Omega plus
  # S[r,r] Omega[c,c] B[r,c]. Without the add-back a warm start does not
  # converge to the lasso solution.
  soft = if(is.null(soft)) {
    m - s %*% B0 %*% om + outer(diag(s), diag(om)) * B0
  } else {
    dbl(soft, p, q)
  }

  fit = .C("blasso", B=as.double(B0), S=as.double(s), M=as.double(m),
           Om=as.double(om), soft=as.double(soft), pin=p, qin=q,
           nin=as.integer(n), lam=as.double(nlam), tol=as.double(tol),
           maxit=as.integer(maxit), totalit=0L, objective=as.double(objective))
  return(list(B=matrix(fit$B, p, q), obj=fit$objective, iterations=fit$totalit))
}
