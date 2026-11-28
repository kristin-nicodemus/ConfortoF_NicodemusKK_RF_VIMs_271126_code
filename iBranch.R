# iBranch: interaction Branching variable importance for randomForest
# Companion code to Conforto F, Generation Scotland, Nicodemus KK (2026).
# Licence: GPL-3.
#
# User-facing functions
#   ibranch_branch(rf, type = "root")  VIMRF-iBranchB (pairwise, p x p)
#   ibranch_tree(rf)                   VIMRF-iBranchT (pairwise, p x p)
#
# Definitions (tree t; r_t = root split variable; S_t = non-root split nodes;
# v(s) = split variable of node s; V_t = variables used in tree t):
#   iBranchB, type = "root" (used in the paper):
#     B(j,k) = sum_t sum_{s in S_t} 1{ {v(s), r_t} = {j,k} },  j != k
#   iBranchB, type = "full" (original ext.R definition):
#     every split node is paired with EACH of its ancestor split nodes
#     (each ancestor-descendant pair of nodes counted once)
#   iBranchT:
#     T(j,k) = sum_t 1{ j in V_t and k in V_t }
# Diagonal (same-variable pairs) is set to NA.

# Pairs of split variables in one tree (rows of randomForest::getTree output:
# col 1-2 = left/right daughter row, col 3 = split variable, 0 for leaves;
# row 1 = root). Returns list(root = 2-col matrix, full = 2-col matrix).
tree_pairs <- function(tr) {
  var <- tr[, 3]
  internal <- which(var != 0)
  parent <- integer(nrow(tr))
  parent[tr[internal, 1]] <- internal
  parent[tr[internal, 2]] <- internal
  nodes <- internal[internal != 1]
  root <- cbind(var[1], var[nodes])
  au <- integer(0); av <- integer(0)
  cur <- nodes; anc <- parent[nodes]
  while (length(cur)) {                       # climb one level at a time
    au <- c(au, var[anc]); av <- c(av, var[cur])
    nxt <- parent[anc]; keep <- nxt > 0
    cur <- cur[keep]; anc <- nxt[keep]
  }
  list(root = root, full = cbind(au, av))
}

# Forest-wide counts as vectors over key = (min - 1) * p + max (upper triangle).
# Memory-light, so it also works for thousands of variables.
forest_counts <- function(rf, p) {
  kr <- vector("list", rf$ntree); kf <- vector("list", rf$ntree)
  for (t in seq_len(rf$ntree)) {
    pr <- tree_pairs(randomForest::getTree(rf, k = t))
    for (nm in c("root", "full")) {
      m <- pr[[nm]]; m <- m[m[, 1] != m[, 2], , drop = FALSE]
      k <- (pmin(m[, 1], m[, 2]) - 1) * p + pmax(m[, 1], m[, 2])
      if (nm == "root") kr[[t]] <- k else kf[[t]] <- k
    }
  }
  list(root = tabulate(unlist(kr), nbins = p * p),
       full = tabulate(unlist(kf), nbins = p * p))
}

counts_to_matrix <- function(cnt, p, nm = NULL) {
  M <- matrix(cnt, p, p, byrow = TRUE)
  M[lower.tri(M)] <- t(M)[lower.tri(M)]
  diag(M) <- NA
  dimnames(M) <- list(nm, nm)
  M
}

# VIMRF-iBranchB. rf: randomForest fitted with keep.forest = TRUE.
# type: "root" (paper) or "full" (all ancestor-descendant pairs).
# sparse = TRUE returns a data.frame(var1, var2, count) of non-zero pairs
# instead of a p x p matrix (recommended for p in the thousands).
ibranch_branch <- function(rf, type = c("root", "full"), sparse = FALSE) {
  type <- match.arg(type)
  nm <- rownames(rf$importance); p <- length(nm)
  cnt <- forest_counts(rf, p)[[type]]
  if (sparse) {
    k <- which(cnt > 0)
    return(data.frame(var1 = nm[(k - 1) %/% p + 1], var2 = nm[(k - 1) %% p + 1], count = cnt[k]))
  }
  counts_to_matrix(cnt, p, nm)
}

# VIMRF-iBranchT: number of trees in which both variables are used.
ibranch_tree <- function(rf) {
  nm <- rownames(rf$importance); p <- length(nm)
  M <- matrix(0, p, p, dimnames = list(nm, nm))
  for (used in randomForest::varUsed(rf, by.tree = TRUE, count = FALSE)) {
    if (length(used) < 2) next
    M[used, used] <- M[used, used] + 1
  }
  diag(M) <- NA
  M
}
