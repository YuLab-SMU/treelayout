## Local aliases for tidytree generics used throughout the layout code.
## `getRoot` and `get.tree` keep the names the moved code already uses.

#' @noRd
getRoot <- tidytree::rootnode

#' @noRd
get.tree <- tidytree::as.phylo

## S3 methods for tbl_tree are dispatched through the tidytree generics
## child()/parent() (imported below); the layout code calls the generics, so
## no direct method bindings are needed here.
