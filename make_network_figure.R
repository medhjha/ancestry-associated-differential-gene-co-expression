# Rewired-network figure from the subtype-independent edges.
# It draws the hub neighborhoods of the 1,710-edge network, colored by direction
# (EUR-tighter stromal in teal, AFR-tighter immune in orange), node size by degree,
# and labels the hub genes. The full 1,710-edge graph is too dense to read, so by
# default it shows the top hubs and the edges among them and their partners.

library(yaml)
library(data.table)
library(igraph)
library(ggraph)
library(ggplot2)

cfg <- read_yaml("config.yaml")
res <- cfg$results
figdir <- file.path(res, "figures"); dir.create(figdir, showWarnings = FALSE)

edges <- fread(file.path(res, "subtype_independent_edges.csv"))
# direction: z > 0 means AFR-tighter (immune); z < 0 means EUR-tighter (stromal)
edges[, dir := ifelse(z > 0, "AFR-tighter (immune)", "EUR-tighter (stromal)")]

# node degree over the whole subtype-independent network
g_all <- graph_from_data_frame(edges[, .(gene1, gene2)], directed = FALSE)
deg <- sort(degree(g_all), decreasing = TRUE)

# keep the top hubs and the edges incident to them, for a readable figure
n_hubs <- 25
hubs <- names(deg)[seq_len(min(n_hubs, length(deg)))]
sub <- edges[gene1 %in% hubs | gene2 %in% hubs]
# cap at the strongest edges so the layout stays legible
if (nrow(sub) > 600) sub <- sub[order(-abs(z))][1:600]

g <- graph_from_data_frame(sub[, .(gene1, gene2, z, dir)], directed = FALSE)
V(g)$deg <- degree(g)
# label only the genuine hubs
V(g)$lab <- ifelse(V(g)$name %in% hubs, V(g)$name, NA)

set.seed(1)
p <- ggraph(g, layout = "fr") +
  geom_edge_link(aes(color = dir), alpha = 0.5, width = 0.4) +
  geom_node_point(aes(size = deg), color = "grey25", fill = "grey85",
                  shape = 21, stroke = 0.3) +
  geom_node_text(aes(label = lab), repel = TRUE, size = 3, max.overlaps = 30) +
  scale_edge_color_manual(values = c("EUR-tighter (stromal)" = "#1b9e77",
                                     "AFR-tighter (immune)" = "#d95f02"),
                          name = NULL) +
  scale_size_continuous(range = c(1.5, 7), guide = "none") +
  labs(title = "Rewired subtype-independent network",
       subtitle = "hub neighborhoods, edges colored by the direction of tightening") +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "grey35"),
        legend.position = "bottom")

ggsave(file.path(figdir, "fig_rewired_network.png"), p, width = 7.5, height = 6.5, dpi = 300)
cat("wrote fig_rewired_network.png with", length(hubs), "hubs and", nrow(sub), "edges shown\n")
