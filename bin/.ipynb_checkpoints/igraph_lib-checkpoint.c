//
//  igraph_lib.c
//  
//
//  Created by Syme, James on 11/17/20.
//

#include <stdio.h>
#include <igraph.h>

int main(void) {}

int *func(igraph_real_t *vec_adjacency, igraph_real_t *vec_weights, igraph_real_t gamma, igraph_real_t randomness, igraph_real_t *membership_out, igraph_integer_t n_nodes, size_t n_edges) {
    
    igraph_t graph;
    igraph_vector_t adjacency, membership, weights, degree;
    igraph_real_t quality;
    igraph_integer_t n_clusters;
    size_t n_edge_specs;

    n_edge_specs = n_edges*2;

    /*initialize vectors*/
    igraph_vector_init_copy(&adjacency, vec_adjacency, n_edge_specs);
    igraph_vector_init_copy(&weights, vec_weights, n_edges);
    igraph_vector_init_seq(&membership, 0, n_nodes - 1);

    /*create the graph and initialize detection*/
    igraph_create(&graph, &adjacency, 0, IGRAPH_UNDIRECTED);
    igraph_vector_init(&degree, igraph_vcount(&graph));
    igraph_degree(&graph, &degree, igraph_vss_all(), IGRAPH_ALL, 1);

    /*iterate*/
    igraph_community_leiden(&graph, &weights, NULL, 0.05, 0.01, 0, &membership, &n_clusters, &quality);
    igraph_community_leiden(&graph, &weights, NULL, 0.05, 0.01, 1, &membership, &n_clusters, &quality);

    printf("Iterated Leiden detection yielded %i communities with quality %.4f.\\n", n_clusters, quality);

    /*copy over to return array*/
    igraph_vector_copy_to(&membership, membership_out);

    igraph_vector_destroy(&membership);
    igraph_vector_destroy(&weights);
    igraph_vector_destroy(&adjacency);
    igraph_destroy(&graph);

    return 0;
}
