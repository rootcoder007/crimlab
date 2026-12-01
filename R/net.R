#' Co-offending graph from an incident table
#'
#' Turns a table of who was recorded in which incident into a network of
#' who offended with whom. It is the one-mode projection of offenders onto
#' incidents: two offenders are joined when they are recorded in the same
#' incident, and the weight of the tie is the number of incidents they
#' share, \eqn{w_{ab} = |I_a \cap I_b|}{w_ab = |I_a and I_b|} with
#' \eqn{I_a} the set of incidents of offender \eqn{a}. An offender recorded
#' twice in one incident counts once there. Offenders who never offend
#' with anyone appear in `nodes` but in no edge; give `nodes` to the
#' network functions to keep them as isolated nodes.
#'
#' Ties are listed in the order each pair is first met: incidents in the
#' order they first appear, and within an incident the pairs of its
#' offenders in the order of the rows; `from` is the offender who appears
#' first in `off`. Labels are compared as text (`as.character()`; a factor
#' by its labels).
#'
#' A tie is a shared record, not proof of a shared offence or of a
#' relationship: arrest and charging practice decide who is recorded
#' together, and a network built from police records is a lead for
#' further inquiry, not a finding about any person.
#'
#' Notation: incidents \eqn{I}, offenders \eqn{a, b}, \eqn{I_a} as above.
#' Algorithm: one pass per incident over the pairs of its distinct
#' offenders, \eqn{O(\sum_I m_I^2)}{O(sum over incidents of m^2)} for
#' \eqn{m_I} offenders. Assumption: a shared record stands for a tie, as
#' the paragraph above qualifies.
#'
#' @param inc Incident identifiers, one per row: a vector of labels with no
#'   missing values.
#' @param off Offender identifiers, one per row: labels, same length.
#' @return A list: `edges`, a data frame with `from`, `to` (offender
#'   labels) and `w` (incidents shared), and `nodes`, every offender in
#'   order of first appearance.
#' @seealso [ntdeg()] and the other network functions, which take
#'   `edges` and `nodes`.
#' @references Reiss, A. J. (1988). Co-offending and criminal careers.
#'   *Crime and Justice*, 10, 117-170. \doi{10.1086/449145}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- coofg(inc = c(1, 1, 1, 2, 2, 3), off = c("a", "b", "c", "a", "b", "d"))
#' g$edges
#' ntdeg(g$edges$from, g$edges$to, w = g$edges$w, nodes = g$nodes)
#' @export
coofg <- function(inc, off) {
  .Call(C_clab_r_coofg, inc, off)
}

#' Degree and strength of each node
#'
#' A graph is an edge list: `from[k]` is tied to `to[k]`. The rules below
#' hold for every network function in crimlab.
#'
#' * Nodes are identified by their labels, compared as text
#'   (`as.character()`; a factor by its labels, unused levels ignored).
#'   Results have one row per node, in the order nodes first appear: each
#'   edge's `from`, then its `to`, edge by edge. With `nodes`, the order is
#'   that of `nodes`, which must hold every label of the edges once; labels
#'   in `nodes` that no edge names are isolated nodes.
#' * A self-loop (`from[k] == to[k]`) is dropped; its node stays.
#' * Repeated edges (the same pair, in either direction when undirected)
#'   are merged into one edge whose weight is the sum of their weights (1
#'   each when `w` is `NULL`). So `deg` counts distinct neighbours and
#'   `wdeg` counts edges or their weight.
#' * A missing value in any argument is an error.
#'
#' Undirected, the degree of node \eqn{v} is \eqn{d_v = |N(v)|}{d_v =
#' |N(v)|}, the count of its distinct neighbours \eqn{N(v)}, and its
#' strength is \eqn{s_v = \sum_{u \in N(v)} w_{uv}}{s_v = sum_(u in N(v))
#' w_uv}, with \eqn{w_{uv}} the merged weight of the tie; directed, `in`
#' and `out` count the distinct senders and receivers and `win` and `wout`
#' sum the weights of the ties in and out. Notation: \eqn{V} the nodes,
#' \eqn{E} the merged edges. Algorithm: one pass, \eqn{O(|E|)}. No
#' assumption: a description of the graph as recorded (missing ties
#' lower every count).
#'
#' @param from,to Labels of the two ends of each edge: vectors of the same
#'   length (zero when `nodes` gives every node) with no missing values.
#' @param w `NULL`, or one positive weight per edge (a tie's strength, such
#'   as the number of co-offences).
#' @param nodes `NULL`, or every node's label once: the node order of the
#'   results and the way to include isolated nodes.
#' @param dir `TRUE` for a directed graph (`from` sends a tie to `to`).
#' @return A data frame with one row per node: `node`, `deg` (distinct
#'   neighbours) and `wdeg` (summed weight); directed, `node`, `in`, `out`,
#'   `deg` (`in + out`), `win`, `wout` and `wdeg`. The degrees sum to twice
#'   the number of distinct edges: see `proof("ntdeg")`.
#' @references Wasserman, S. and Faust, K. (1994). *Social Network Analysis:
#'   Methods and Applications*. Cambridge University Press.
#'   \doi{10.1017/CBO9780511815478}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntdeg(c("a", "a", "b", "a"), c("b", "c", "c", "b"))
#' ntdeg(c("a", "a"), c("b", "c"), nodes = c("c", "b", "a", "z"), dir = TRUE)
#' @export
ntdeg <- function(from, to, w = NULL, nodes = NULL, dir = FALSE) {
  .Call(C_clab_r_ntdeg, from, to, w, nodes, dir)
}

#' Betweenness of each node
#'
#' How often a node lies on the shortest paths between other nodes: a
#' high score marks a go-between whose removal would lengthen or cut
#' paths. The betweenness of node \eqn{v} is the sum, over pairs of other
#' nodes, of the share of their shortest paths that pass through it
#' (Freeman 1977), \deqn{C_B(v) = \sum_{s \ne v \ne t}
#' \frac{\sigma_{st}(v)}{\sigma_{st}},}{C_B(v) = sum_(s != v != t)
#' sigma_st(v) / sigma_st,} with \eqn{\sigma_{st}}{sigma_st} the number of
#' shortest paths from \eqn{s} to \eqn{t} and
#' \eqn{\sigma_{st}(v)}{sigma_st(v)} the number of them through \eqn{v}
#' (a pair with no path adds 0), by Brandes' algorithm in O(nodes x
#' edges) time. Paths are counted in steps: weights are tie
#' strengths, not lengths, and are not taken. An undirected pair is counted
#' once. Graph rules as in [ntdeg()]. Notation: nodes \eqn{s, t, v}.
#' Algorithm: Brandes' breadth-first accumulation from every source.
#' Assumption: information or influence travels along shortest paths
#' only, which real networks need not follow.
#'
#' @inheritParams ntdeg
#' @param norm `TRUE` to divide by the number of pairs of other nodes,
#'   `(n - 1)(n - 2)` directed or `(n - 1)(n - 2) / 2` undirected, as
#'   `igraph::betweenness(normalized` `= TRUE)` does; `NaN` for fewer than 3
#'   nodes.
#' @return A data frame: `node`, `btw`.
#' @references Brandes, U. (2001). A faster algorithm for betweenness
#'   centrality. *Journal of Mathematical Sociology*, 25(2), 163-177.
#'   \doi{10.1080/0022250X.2001.9990249}
#'
#'   Freeman, L. C. (1977). A set of measures of centrality based on
#'   betweenness. *Sociometry*, 40(1), 35-41. \doi{10.2307/3033543}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntbtw(c(1, 2, 3), c(2, 3, 4))
#' @export
ntbtw <- function(from, to, nodes = NULL, dir = FALSE, norm = FALSE) {
  .Call(C_clab_r_ntbtw, from, to, nodes, dir, norm)
}

#' Closeness of each node
#'
#' How near a node is to the others, in steps along the ties. With
#' \eqn{d(v, u)} the length of the shortest path from \eqn{v} to \eqn{u}
#' and \eqn{R(v)} the other nodes \eqn{v} reaches, \deqn{\mathrm{cls}(v) =
#' \frac{1}{\sum_{u \in R(v)} d(v, u)}, \quad \mathrm{ncls}(v) =
#' \frac{|R(v)|}{\sum_{u \in R(v)} d(v, u)}, \quad \mathrm{hrm}(v) =
#' \sum_{u \ne v} \frac{1}{d(v, u)},}{
#' cls(v) = 1 / sum_(u in R(v)) d(v, u),
#' ncls(v) = |R(v)| / sum_(u in R(v)) d(v, u),
#' hrm(v) = sum_(u != v) 1 / d(v, u),}
#' where in `hrm` a node not reached adds 0 (Freeman 1978;
#' Marchiori and Latora 2000). Distances are counted in steps (weights are
#' not taken), along edges' directions when `dir = TRUE`
#' (out-distances). A disconnected graph is
#' handled in the two standard ways, both returned: `cls` and `ncls` count
#' only the nodes a node reaches (as `igraph::closeness()` does), so a node
#' close to the few it reaches scores high; `hrm`, the harmonic centrality,
#' sums `1 / distance` over every other node, an unreachable one adding 0,
#' so reaching more nodes always scores more. Graph rules as in [ntdeg()].
#' Notation: nodes \eqn{u, v}. Algorithm: one breadth-first search per
#' node, \eqn{O(|V| |E|)}{O(nodes edges)}. Assumption: distance in steps
#' is the relevant one.
#'
#' @inheritParams ntdeg
#' @return A data frame: `node`, `reach` (nodes reached), `cls` (1 / the
#'   summed distance to them), `ncls` (`reach` / that sum, the inverse mean
#'   distance; `cls` and `ncls` are `NaN` when nothing is reached) and `hrm`
#'   (the harmonic centrality).
#' @references Freeman, L. C. (1978). Centrality in social networks:
#'   conceptual clarification. *Social Networks*, 1(3), 215-239.
#'   \doi{10.1016/0378-8733(78)90021-7}
#'
#'   Marchiori, M. and Latora, V. (2000). Harmony in the small-world.
#'   *Physica A*, 285(3-4), 539-546. \doi{10.1016/S0378-4371(00)00311-3}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntcls(c(1, 2, 3), c(2, 3, 4), nodes = 1:5)
#' @export
ntcls <- function(from, to, nodes = NULL, dir = FALSE) {
  .Call(C_clab_r_ntcls, from, to, nodes, dir)
}

#' Eigenvector centrality of each node
#'
#' Scores a node high when it is tied to nodes that themselves score
#' high: well connected to the well connected. The scores are the leading
#' eigenvector of the (weighted) adjacency matrix \eqn{A} of the
#' undirected graph, \deqn{A x = \lambda x, \quad \max_v x_v = 1,}{A x =
#' lambda x, max_v x_v = 1,} with \eqn{\lambda}{lambda} the largest eigenvalue
#' (`value`) and \eqn{x_v} the score of node \eqn{v} (Bonacich 1972). It
#' is found by power iteration on `A + c I`, `c` the largest weight, which has
#' the
#' same eigenvectors and whose leading eigenvalue is strictly dominant even
#' on a bipartite graph (a co-offending network between two roles, a star),
#' where plain power iteration oscillates. The iteration starts from 1 for
#' every node and stops when no value changes by `tol` or more between two
#' steps, or after `maxit` steps (then `conv` is `FALSE`). Notation:
#' \eqn{A = (w_{uv})}{A = (w_uv)} the merged weights, \eqn{x} the scores.
#' Assumption: centrality is passed on along ties in proportion to
#' their weights (Bonacich's model).
#'
#' On a disconnected graph the leading eigenvector lives on the components
#' with the largest leading eigenvalue; every other component gets 0 (each
#' component is iterated and scaled on its own, and a component whose
#' eigenvalue falls short of the largest by more than 1e-10 of it is set
#' to 0). When several components share the largest eigenvalue each is
#' scaled to a maximum of 1: any mix of them is an eigenvector too, so
#' compare nodes within a component. A graph without edges gives 1 for
#' every node. Graph rules as in [ntdeg()].
#'
#' @inheritParams ntdeg
#' @param tol The stopping tolerance: one number between 0 and 1.
#'   Default `1e-13`.
#' @param maxit The most steps: one whole number, at least 1. Default `1e5`.
#' @return A list: `cent`, a data frame with `node` and `evc`; `value`, the
#'   leading eigenvalue; `iter`, the steps taken; `conv`, whether the
#'   tolerance was met.
#' @references Bonacich, P. (1972). Factoring and weighting approaches to
#'   status scores and clique identification. *Journal of Mathematical
#'   Sociology*, 2(1), 113-120. \doi{10.1080/0022250X.1972.9989806}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntevc(c("hub", "hub", "hub", "a"), c("a", "b", "c", "b"))
#' @export
ntevc <- function(from, to, w = NULL, nodes = NULL, tol = 1e-13,
                  maxit = 100000) {
  .Call(C_clab_r_ntevc, from, to, w, nodes, tol, maxit)
}

#' k-core of each node
#'
#' The coreness of a node is the largest k such that it belongs to a
#' subgraph in which every node has at least k neighbours (Seidman 1983),
#' computed in O(nodes + edges) by the algorithm of Batagelj and
#' Zaversnik. The cores are nested: the (k + 1)-core lies inside the
#' k-core (`proof("ntcore")`). Edges are taken as undirected, without
#' weights. Graph rules as in [ntdeg()]. Assumption: none; a
#' description of the recorded graph.
#'
#' @details
#' On the simple undirected graph \eqn{G = (V, E)} that the graph rules
#' leave (loops dropped, repeated edges merged, directions and weights
#' ignored), the \eqn{k}-core \eqn{H_k} is the largest subgraph in which
#' every node has degree at least \eqn{k} within \eqn{H_k}, and
#' \deqn{\mathrm{core}(v) = \max\{k \ge 0 : v \in H_k\}.}{core(v) =
#' max{k >= 0 : v in H_k}.}
#' It is computed by peeling: nodes are bucket-sorted by degree and
#' repeatedly the node of least current degree is removed, its coreness
#' being its degree at removal and its neighbours' degrees reduced, never
#' below that value (Batagelj and Zaversnik 2003). An isolated node has
#' core 0; the largest core value is the degeneracy of the graph.
#'
#' @inheritParams ntdeg
#' @return A data frame: `node`, `core`.
#' @references Seidman, S. B. (1983). Network structure and minimum
#'   degree. *Social Networks*, 5(3), 269-287.
#'   \doi{10.1016/0378-8733(83)90028-X}
#'
#'   Batagelj, V. and Zaversnik, M. (2003). An O(m) algorithm for cores
#'   decomposition of networks. arXiv preprint cs/0310049.
#'   \doi{10.48550/arXiv.cs/0310049}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntcore(c(1, 1, 1, 2, 2, 3, 4), c(2, 3, 4, 3, 4, 4, 5))
#' @export
ntcore <- function(from, to, nodes = NULL) {
  .Call(C_clab_r_ntcore, from, to, nodes)
}

#' Connected components
#'
#' Weak components join nodes linked by edges in either direction; strong
#' components (Tarjan's algorithm, without recursion) join nodes that
#' reach each other along the edges' directions. Undirected, the two
#' coincide. Components are numbered 1, 2, ... in the order of their first
#' node. Graph rules as in [ntdeg()].
#'
#' @details
#' With \eqn{u \to^* v}{u ->* v} meaning that a directed path leads from
#' \eqn{u} to \eqn{v} (every node reaches itself), the strong components
#' are the classes of the equivalence \eqn{u \sim v \iff u \to^* v
#' \text{ and } v \to^* u}{u ~ v iff u ->* v and v ->* u}, and the weak
#' components those of the same relation on the graph with every edge
#' made two-way (breadth-first search). With `dir = FALSE` every edge is
#' two-way and `strong` equals `weak`. Each numbering is 1, 2, ... in the
#' order in which the components' first nodes appear in the node order
#' of [ntdeg()] (not by size). Both take \eqn{O(|V| + |E|)}{O(nodes +
#' edges)} time; Tarjan's algorithm runs with an explicit stack, so long
#' paths cannot overflow the C stack. Notation: \eqn{V}, \eqn{E} as in
#' [ntdeg()]. Assumption: none; a description of the recorded graph.
#'
#' @inheritParams ntdeg
#' @return A data frame: `node`, `weak`, `strong`.
#' @references Tarjan, R. (1972). Depth-first search and linear graph
#'   algorithms. *SIAM Journal on Computing*, 1(2), 146-160.
#'   \doi{10.1137/0201010}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntcmp(c("a", "b", "c", "x"), c("b", "c", "a", "y"), dir = TRUE)
#' @export
ntcmp <- function(from, to, nodes = NULL, dir = FALSE) {
  .Call(C_clab_r_ntcmp, from, to, nodes, dir)
}

#' Communities by the Louvain method
#'
#' Groups nodes to raise the modularity (see [ntmod()]) of the undirected,
#' weighted graph (Blondel et al. 2008). Each level visits the nodes in
#' node order when `seed` is `NULL`, or in a random order drawn from `seed`
#' (one stream for the whole run), and moves each to the neighbouring
#' community with the largest gain in modularity, the first met among
#' equal gains, when that gain beats staying by more than 1e-12 of the
#' node's strength; passes repeat until none moves a node. The communities
#' then become the nodes of the next level, and a level that moves nothing
#' ends the run. The result is the same on every platform for the same
#' input and seed.
#'
#' The method is a heuristic: different orders reach different local
#' optima (on Zachary's karate club, modularity from about 0.39 to the
#' optimum 0.4198), so run several seeds and keep the best. Graph rules as
#' in [ntdeg()]; isolated nodes stay alone.
#'
#' @details
#' \strong{Objective.} On the undirected weighted graph with merged
#' weights \eqn{w_{uv}}, strengths \eqn{k_u = \sum_v w_{uv}}{k_u = sum_v
#' w_uv} and \eqn{2m = \sum_u k_u}{2m = sum_u k_u}, the modularity of a
#' partition at resolution \eqn{\gamma}{gamma} is that of [ntmod()].
#'
#' \strong{Local moving.} At a level whose nodes (the original nodes, or
#' the communities of the level before, with the weight inside a
#' community kept as a loop) start in communities of their own, node
#' \eqn{i} is taken out of its community \eqn{C_i}{C_i}, and the score of
#' joining community \eqn{c} is
#' \deqn{g_c = k_{i,c} - \gamma\,\frac{\Sigma_c\, k_i}{2m},}{g_c = k_i,c -
#' gamma Sigma_c k_i / (2m),}
#' \eqn{k_{i,c}} the weight from \eqn{i} to the nodes of \eqn{c} (its
#' loop excluded) and \eqn{\Sigma_c}{Sigma_c} the summed strength of
#' \eqn{c} without \eqn{i}; \eqn{g_c} is \eqn{m} times the change in
#' modularity of moving \eqn{i} from alone into \eqn{c}. The node goes to
#' the neighbouring community of largest \eqn{g_c} provided it exceeds
#' \eqn{g_{C_i}}{g_C_i} by more than \eqn{10^{-12} k_i}{1e-12 k_i}; among
#' equal scores the first met along the node's ties wins. Passes over the
#' nodes, in node order or in a random permutation drawn anew at each
#' level from `seed`, repeat until a pass moves nothing (at most 1000
#' passes). A level that moves nothing ends the run; otherwise its
#' communities, renumbered by first node, become the nodes of the next.
#' `q` is the modularity of the final partition by [ntmod()].
#'
#' \strong{Properties.} Each accepted move raises the modularity, so the
#' run ends; the partition is a local optimum for moves of the last
#' level's nodes, not a global one (maximising modularity is NP-hard),
#' and single original nodes may still gain by moving. No refinement step
#' (as in the Leiden method) is made, so a community may be internally
#' disconnected. A level costs \eqn{O(|E|)}{O(edges)} per pass.
#' `igraph::cluster_louvain()` makes the same kind of moves with its own
#' order and tie rules, so its partitions can differ from these.
#' Notation as above. Assumption: modularity measures community
#' structure only against its null of a random graph with the same
#' strengths; communities are descriptions, not groups that exist.
#'
#' @inheritParams ntdeg
#' @param res The resolution: one positive number; above 1 favours smaller
#'   communities. Default 1.
#' @param seed `NULL` for node order, or one whole number from 0.
#' @return A list: `memb`, a data frame with `node` and `comm`
#'   (communities numbered 1, 2, ... in the order of their first node);
#'   `q`, its modularity; `levels`, the levels that moved a node.
#' @references Blondel, V. D., Guillaume, J.-L., Lambiotte, R. and
#'   Lefebvre, E. (2008). Fast unfolding of communities in large networks.
#'   *Journal of Statistical Mechanics: Theory and Experiment*, 2008(10),
#'   P10008.
#'   \doi{10.1088/1742-5468/2008/10/P10008}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' e <- c(1, 1, 2, 4, 4, 5, 3)
#' f <- c(2, 3, 3, 5, 6, 6, 4)
#' ntlvn(e, f)
#' @export
ntlvn <- function(from, to, w = NULL, nodes = NULL, res = 1, seed = NULL) {
  .Call(C_clab_r_ntlvn, from, to, w, nodes, res, seed)
}

#' Modularity of a partition
#'
#' How much more weight falls inside the communities of a partition than
#' chance would put there, given each node's strength:
#' \deqn{Q = \sum_c \Big[\frac{\mathrm{in}_c}{2m} - \gamma
#' \Big(\frac{\mathrm{tot}_c}{2m}\Big)^2\Big],}{Q = sum_c [in_c / (2m) -
#' gamma (tot_c / (2m))^2],} where \eqn{\mathrm{in}_c}{in_c} is the weight
#' of edges inside community \eqn{c} (counted from both ends),
#' \eqn{\mathrm{tot}_c}{tot_c} the summed strength of its nodes, \eqn{2m}
#' the total strength and \eqn{\gamma}{gamma} the resolution `res`
#' (Newman and Girvan 2004), on the undirected, weighted graph. At `res =
#' 1` it lies between -1/2 and 1 (`proof("ntmod")`). `NaN` for a graph
#' without edges. Graph rules as in [ntdeg()]. Algorithm: one pass over
#' the edges, \eqn{O(|E|)}. Assumption: the null model of the
#' configuration graph with the same strengths.
#'
#' @inheritParams ntdeg
#' @param memb The community of each node: labels, either named by node
#'   (every node named once; other names are ignored) or unnamed, one per
#'   node in the order the network functions report nodes.
#' @param res The resolution: one number, at least 0. Default 1.
#' @return The modularity, one number.
#' @references Newman, M. E. J. and Girvan, M. (2004). Finding and
#'   evaluating community structure in networks. *Physical Review E*,
#'   69(2), 026113. \doi{10.1103/PhysRevE.69.026113}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntmod(c(1, 1, 2, 4, 4, 5, 3), c(2, 3, 3, 5, 6, 6, 4),
#'       memb = c(1, 1, 1, 2, 2, 2))
#' @export
ntmod <- function(from, to, memb, w = NULL, nodes = NULL, res = 1) {
  .Call(C_clab_r_ntmod, from, to, memb, w, nodes, res)
}

#' Brokerage roles
#'
#' Counts how often each node stands between two others who have no tie
#' of their own, by the groups the three belong to. For each node v it
#' counts the two-paths `i -> v -> j` with `i != j` and no tie `i -> j`
#' (v brokers between them), by the roles of Gould and
#' Fernandez (1989), given each node's group: `coord` (coordinator: i, v
#' and j in one group), `itin` (itinerant: i and j in one group, v in
#' another), `repr` (representative: v in i's group, j outside), `gate`
#' (gatekeeper: v in j's group, i outside) and `liais` (liaison: three
#' groups). Undirected, each tie runs both ways, so each unordered pair of
#' neighbours counts twice and `repr` equals `gate`.
#' Weights are not taken. Graph rules as in [ntdeg()]. Raw counts only:
#' the expected counts and z-scores of Gould and Fernandez are not given.
#'
#' @details
#' With \eqn{A} the directed adjacency of the graph (both directions for
#' an undirected one) and \eqn{g(\cdot)}{g(.)} the groups, the count of
#' role \eqn{r} for broker \eqn{v} is
#' \deqn{b_r(v) = \#\{(i, j) : i \ne j,\ A_{iv} = A_{vj} = 1,\ A_{ij} =
#' 0,\ \rho(g_i, g_v, g_j) = r\},}{b_r(v) = #{(i, j) : i != j, A_iv =
#' A_vj = 1, A_ij = 0, rho(g_i, g_v, g_j) = r},}
#' the role \eqn{\rho}{rho} being the first that holds of: coordinator
#' \eqn{g_i = g_v = g_j}{g_i = g_v = g_j}; itinerant \eqn{g_i =
#' g_j}{g_i = g_j}; representative \eqn{g_i = g_v}{g_i = g_v}; gatekeeper
#' \eqn{g_v = g_j}{g_v = g_j}; liaison otherwise. `total` is
#' \eqn{\sum_r b_r(v)}{sum_r b_r(v)}. A tie \eqn{j \to i}{j -> i} does not
#' stop \eqn{(i, j)} from counting in a directed graph: only \eqn{i \to
#' j}{i -> j} does. Time \eqn{O(\sum_v d^{-}_v d^{+}_v)}{O(sum over v of
#' in-degree times out-degree)}. Notation: \eqn{i \to v \to j}{i -> v ->
#' j} a two-path with broker \eqn{v}; algorithm: every two-path
#' enumerated; assumption: groups are fixed attributes and an open
#' two-path is brokerage, as Gould and Fernandez define it.
#'
#' @inheritParams ntdeg
#' @param grp The group of each node: labels, named by node or one per
#'   node in node order, as `memb` in [ntmod()].
#' @return A data frame: `node`, `grp` (as text), `coord`, `itin`, `repr`,
#'   `gate`, `liais` and `total`.
#' @references Gould, R. V. and Fernandez, R. M. (1989). Structures of
#'   mediation: a formal approach to brokerage in transaction networks.
#'   *Sociological Methodology*, 19, 89-126. \doi{10.2307/270949}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ntbrk(c("a", "b", "b"), c("b", "c", "d"),
#'       grp = c(a = "x", b = "y", c = "y", d = "z"), dir = TRUE)
#' @export
ntbrk <- function(from, to, grp, nodes = NULL, dir = FALSE) {
  .Call(C_clab_r_ntbrk, from, to, grp, nodes, dir)
}

#' Cheeger bounds on a network's bottleneck
#'
#' Says how cleanly a network splits in two: a small value means a
#' bottleneck, a few ties holding two parts together. The conductance of
#' a set of nodes \eqn{S} is \deqn{\phi(S) = \frac{w(S, \bar S)}{\min\{
#' \mathrm{vol}(S), \mathrm{vol}(\bar S)\}},}{phi(S) = w(S, S') / min(vol(S),
#' vol(S')),} with \eqn{w(S, \bar S)}{w(S, S')} the weight of the edges
#' leaving it, \eqn{\bar S}{S'} the rest of the nodes and
#' \eqn{\mathrm{vol}}{vol} the summed strength; the graph's conductance
#' \eqn{h} is the least \eqn{\phi(S)}{phi(S)} over all sets. Finding
#' \eqn{h} is hard, but the second-smallest eigenvalue \eqn{\lambda_2}{lambda2}
#' (`lambda2`) of the normalised Laplacian \eqn{I - D^{-1/2} A
#' D^{-1/2}}{I - D^(-1/2) A D^(-1/2)}, with \eqn{D} the diagonal of the
#' strengths, brackets it (Cheeger's inequality; the lower half is
#' `proof("ntchg")`): \deqn{\frac{\lambda_2}{2} \le h \le \sqrt{2
#' \lambda_2}.}{lambda2 / 2 <= h <= sqrt(2 lambda2).}
#' The sweep over the eigenvector finds a set whose conductance (`sweep`)
#' is at most `sqrt(2 lambda2)`; h is at most `sweep`.
#'
#' `lambda2` is found by power iteration on `(I + D^-1/2 A D^-1/2) / 2`
#' kept orthogonal to `D^1/2 1`, from a fixed pseudo-random start, until
#' the residual is below `tol` or after `maxit` steps (`conv` `FALSE`).
#' Convergence is slow when `lambda2` and the next eigenvalue are close
#' (long paths, large sparse graphs). The graph is undirected and must be
#' connected; weights are tie strengths. Graph rules as in [ntdeg()].
#' Notation: \eqn{A} the merged weights, \eqn{D} the strengths, \eqn{S}
#' a set of nodes. Assumption: none beyond a connected recorded graph;
#' the bounds are exact inequalities, `sweep` one set found.
#'
#' @inheritParams ntevc
#' @param tol The stopping tolerance: one number between 0 and 1.
#'   Default `1e-10`.
#' @param maxit The most steps: one whole number, at least 1. Default `1e5`.
#' @return A list: `bound`, a named vector `lambda2`, `lower`
#'   (`lambda2 / 2`), `upper` (`sqrt(2 lambda2)`) and `sweep`; `set`, the
#'   labels of the sweep set; `iter`; `conv`.
#' @seealso [ntlvn()] to find the communities on either side.
#' @references Chung, F. R. K. (1997). *Spectral Graph Theory*. CBMS
#'   Regional Conference Series in Mathematics 92. American Mathematical
#'   Society. \doi{10.1090/cbms/092}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # two triangles joined by one edge
#' ntchg(c(1, 1, 2, 4, 4, 5, 3), c(2, 3, 3, 5, 6, 6, 4))
#' @export
ntchg <- function(from, to, w = NULL, nodes = NULL, tol = 1e-10,
                  maxit = 100000) {
  .Call(C_clab_r_ntchg, from, to, w, nodes, tol, maxit)
}
