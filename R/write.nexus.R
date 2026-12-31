## write.nexus.R (2026-12-31)

##   Write Tree File in Nexus Format

## Copyright 2003-2026 Emmanuel Paradis

## This file is part of the R-package `ape'.
## See the file ../COPYING for licensing issues.

.codeLabelsForNexus <- function(x)
{
    i <- grep("[[:space:]]", x)
    if (length(i)) x[i] <- paste0('"', x[i], '"')
    x
}

write.nexus <- function(..., file = "", translate = TRUE,
                        digits = 10, translate.nodes = FALSE)
{
    obj <- .getTreesFromDotdotdot(...) # collect the trees -> obj
    ntree <- length(obj)

    if (!translate) translate.nodes <- FALSE

    TAXLABELS <- attr(obj, "TipLabel") # is obj "compressed"?
    if (is.null(TAXLABELS)) { # no
        TAXLABELS <- unique(unlist(lapply(obj, "[[", "tip.label")))
        if (translate) {
            for (i in 1:ntree) {
                z <- obj[[i]]$tip.label
                obj[[i]]$tip.label <- as.character(match(z, TAXLABELS))
            }
        } else { # need to quote for Nexus
            for (i in 1:ntree)
                obj[[i]]$tip.label <- .codeLabelsForNexus(obj[[i]]$tip.label)
        }
    } else { # yes
        if (!translate) {
            ## need to quote for Nexus:
            attr(obj, "TipLabel") <- .codeLabelsForNexus(TAXLABELS)
            obj <- .uncompressTipLabel(obj)
        } else {
            ## the tips are already "tokenized" 1, ..., N
            for (i in 1:ntree)
                obj[[i]]$tip.label <- as.character(1:N)
        }
    }

    if (translate.nodes) {
        node_labels <- unique(unlist(lapply(obj, "[[", "node.label")))
        TAXLABELS <- unique(c(TAXLABELS, node_labels))
        for (i in 1:ntree) {
            lab <- obj[[i]]$node.label
            obj[[i]]$node.label <- as.character(match(lab, TAXLABELS))
        }
    }

    ## keep a copy with the original labels
    TAXLABELS_2 <- .codeLabelsForNexus(TAXLABELS)

    cat("#NEXUS\n", file = file)
    cat(paste("[R-package APE, ", date(), "]\n\n", sep = ""),
        file = file, append = TRUE)

    N <- length(TAXLABELS)

    cat("BEGIN TAXA;\n", file = file, append = TRUE)
    cat(paste("\tDIMENSIONS NTAX = ", N, ";\n", sep = ""),
        file = file, append = TRUE)
    cat("\tTAXLABELS\n", file = file, append = TRUE)
    cat(paste("\t\t", TAXLABELS_2, sep = ""),
        sep = "\n", file = file, append = TRUE)
    cat("\t;\n", file = file, append = TRUE)
    cat("END;\n", file = file, append = TRUE)

    cat("BEGIN TREES;\n", file = file, append = TRUE)
    if (translate) {
        cat("\tTRANSLATE\n", file = file, append = TRUE)
        tails <- c(rep(",", N - 1L), "")
        X <- paste("\t\t", 1:N, "\t", TAXLABELS_2, tails, sep = "")
        cat(X, file = file, append = TRUE, sep = "\n")
        class(obj) <- NULL
        cat("\t;\n", file = file, append = TRUE)
    }

    title <- names(obj)
    if (is.null(title)) {
        title <- rep("UNTITLED", ntree)
    } else {
        if (any(s <- title == ""))
            title[s] <- "UNTITLED"
    }

    rooted <- sapply(obj, is.rooted)
    root.tag <- c("= [&U] ", "= [&R] ")[rooted + 1L]

    for (i in 1:ntree) {
        if (!inherits(obj[[i]], "phylo")) next
        cat("\tTREE *", title[i], root.tag[i],
            file = file, append = TRUE)
        cat(.write.tree2(obj[[i]], digits, "", FALSE),
            "\n", sep = "", file = file, append = TRUE)
    }
    cat("END;\n", file = file, append = TRUE)
}
