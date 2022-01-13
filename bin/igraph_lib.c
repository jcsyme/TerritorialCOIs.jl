//
//  igraph_lib.c
//
//
//  Created by Syme, James on 11/17/20.
//

#include <stdio.h>
#include <igraph.h>

int main(void) {}

int *call_igraph_community_leiden(igraph_real_t *vec_adjacency, igraph_real_t *vec_weights, igraph_real_t resolution_parameter, igraph_real_t beta, igraph_real_t *membership_out, igraph_integer_t n_nodes, igraph_integer_t n_iterations, igraph_integer_t max_iterations, size_t n_edges) {

    igraph_t graph;
    igraph_vector_t adjacency, membership, weights, degree;
    igraph_real_t quality, qual_cur;
    igraph_integer_t n_clusters;

    const igraph_real_t thresh = 0.0001;
    const igraph_integer_t max_iter = (max_iterations > 1) ? max_iterations : 1;
    const size_t n_edge_specs = n_edges*2;

    /*initialize vectors*/
    igraph_vector_init_copy(&adjacency, vec_adjacency, n_edge_specs);
    igraph_vector_init_copy(&weights, vec_weights, n_edges);
    igraph_vector_init_seq(&membership, 0, n_nodes - 1);

    /*create the graph and initialize detection*/
    igraph_create(&graph, &adjacency, 0, IGRAPH_UNDIRECTED);
    igraph_vector_init(&degree, igraph_vcount(&graph));
    igraph_degree(&graph, &degree, igraph_vss_all(), IGRAPH_ALL, 1);

    /*iterate*/
    igraph_integer_t i = 0;
    if (n_iterations > 0) {
        while (i < n_iterations) {
            igraph_community_leiden(&graph, &weights, NULL, resolution_parameter, beta, i, &membership, &n_clusters, &quality);
            i++;
        }
    }
    else
    {
        qual_cur = -1.0;
        quality = 0.0;
        while ((quality - qual_cur > thresh) && (i < max_iter)) {
            qual_cur = quality;
            igraph_community_leiden(&graph, &weights, NULL, resolution_parameter, beta, i, &membership, &n_clusters, &quality);
            i++;
        };
    };
    printf("Iterated Leiden detection yielded %i communities with quality %.4f and %i iterations.\\n", n_clusters, quality, i);

    /*copy over to return array*/
    igraph_vector_copy_to(&membership, membership_out);
    igraph_vector_destroy(&membership);
    igraph_vector_destroy(&weights);
    igraph_vector_destroy(&adjacency);
    igraph_destroy(&graph);

    return 0;
}
