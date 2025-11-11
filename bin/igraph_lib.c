//
//  igraph_lib.c
//
//
//  Created by Syme, James on 11/17/20.
//

#include <stdio.h>
#include <igraph.h>

int main(void) {}

// requires igraph 9.6+
igraph_real_t call_igraph_community_leiden(
    igraph_integer_t *vec_adjacency, 
    igraph_real_t *vec_weights, 
    igraph_real_t resolution_parameter, 
    igraph_real_t beta, 
    igraph_integer_t *membership_out, 
    igraph_integer_t n_vertices, 
    size_t n_edges, 
    igraph_integer_t n_iterations
) {

    igraph_integer_t n_clusters, i;
    igraph_real_t quality;
    igraph_real_t *quality_out;
    igraph_t graph;
    igraph_vector_int_t adjacency;
    igraph_vector_int_t membership;
    igraph_vector_t weights;

    const size_t n_edge_specs = n_edges*2;

    /*initialize vectors - start with adjacency*/
    igraph_vector_int_init(&adjacency, n_edge_specs);
    for (i = 0; i < n_edge_specs; i++) {
        VECTOR(adjacency)[i] = vec_adjacency[i];
    }
    /*membership*/
    igraph_vector_int_init(&membership, n_vertices);
    /*weights*/
    igraph_vector_init(&weights, n_edges);
    for (i = 0; i < n_edges; i++) {
        VECTOR(weights)[i] = vec_weights[i];
    }

    /*create the graph and cluster*/
    igraph_create(&graph, &adjacency, 0, IGRAPH_UNDIRECTED);
    igraph_community_leiden(
        &graph, 
        &weights, 
        NULL, 
        NULL, 
        resolution_parameter, 
        beta, 
        0, 
        n_iterations, 
        &membership, 
        &n_clusters, 
        &quality
    );

    /*copy over to input membership array and clear pointers*/
    for (i = 0; i < n_vertices; i++) {
        membership_out[i] = VECTOR(membership)[i];
    }
    igraph_vector_int_destroy(&adjacency);
    igraph_vector_int_destroy(&membership);
    igraph_vector_destroy(&weights);
    igraph_destroy(&graph);

    return quality;
}
