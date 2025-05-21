#include "bh.h"
#include "bh_blocked_traversal.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"

#define DEBUG

bool is_leaf(PolarNode *node) {
    return node->child[0] == NULL && node->child[1] == NULL && node->child[2] == NULL && node->child[3] == NULL &&
           node->child[4] == NULL && node->child[5] == NULL && node->child[6] == NULL && node->child[7] == NULL;
}

// linearize tree by traversing with DFS
int linearize_tree(PolarNode *node, double *x_array, double *y_array, double *z_array, double *m_array) {
    if (!node) return 0;

    if (is_leaf(node)){
        #ifdef DEBUG
        printf("Leaf node found at (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
        #endif

        *x_array = node->com_xcomp;
        *y_array = node->com_ycomp;
        *z_array = node->com_zcomp;
        *m_array = node->mass;
        return 1;
    }
    // internal node
    int count = 0;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            count += linearize_tree(node->child[i], x_array + count, y_array + count, z_array + count, m_array + count);
        }
    }
    return count;
}

void calculate_forces_blocked_traversal(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {
    PolarNode *root = new_pnode();
    FLOP(2);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;

    // build the tree
    for (int i = 0; i < n_bodies; ++i) {
        #ifdef DEBUG
            printf("Inserting body %d, x:%f, y:%f, z:%f\n", i, bodies[i].x, bodies[i].y, bodies[i].z);
        #endif
        polar_insert(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m);
    }

    // linearize the tree
    double *x_array = malloc(sizeof(double) * n_bodies);
    double *y_array = malloc(sizeof(double) * n_bodies);
    double *z_array = malloc(sizeof(double) * n_bodies);
    double *m_array = malloc(sizeof(double) * n_bodies);

    int count = linearize_tree(root, x_array, y_array, z_array, m_array);

    printf("count: %d\n", count);

    // calculate forces using the tree
    for (int i = 0; i < n_bodies; ++i) {
        polar_force(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, &fr[i], &fphi[i], &ftheta[i]);
    }

    free_tree(root); // Free the tree after use
}
