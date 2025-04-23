//Barnes-Hut Algorithm -- Implementation in 2D

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#include <stdbool.h>
#include <string.h>
#include "bhHeaders.h"

struct linkedList* begin;
struct linkedList* end;

void save_initialization_data(const char* filename, struct body* bodies, int N_PARTICLES) {
    FILE* file = fopen(filename, "w");
    if (!file) {
        fprintf(stderr, "Error: Could not open file %s for writing.\n", filename);
        exit(1);
    }

    // Write the number of particles as the first line
    fprintf(file, "%d\n", N_PARTICLES);

    // Write the particle data
    for (int i = 0; i < N_PARTICLES; i++) {
        fprintf(file, "%f,%f,%f,%f\n", bodies[i].pos.x, bodies[i].pos.y, bodies[i].mass, bodies[i].charge);
    }

    fclose(file);
    printf("Initialization data saved to %s\n", filename);
}

void load_initialization_data(const char* filename, struct body** bodies, struct point** Forces, int* N_PARTICLES) {
    FILE* file = fopen(filename, "r");
    if (!file) {
        fprintf(stderr, "Error: Could not open file %s for reading.\n", filename);
        exit(1);
    }

    // Read the number of particles from the first line
    if (fscanf(file, "%d\n", N_PARTICLES) != 1) {
        fprintf(stderr, "Error: Failed to read the number of particles from %s.\n", filename);
        fclose(file);
        exit(1);
    }

    // Allocate memory for bodies and forces based on N_PARTICLES
    *bodies = malloc(sizeof(struct body) * (*N_PARTICLES));
    *Forces = malloc(sizeof(struct point) * (*N_PARTICLES));
    if (!(*bodies) || !(*Forces)) {
        fprintf(stderr, "Error: Memory allocation failed.\n");
        fclose(file);
        exit(1);
    }

    // Read the particle data
    for (int i = 0; i < *N_PARTICLES; i++) {
        if (fscanf(file, "%lf,%lf,%lf,%lf\n", &(*bodies)[i].pos.x, &(*bodies)[i].pos.y, 
                   &(*bodies)[i].mass, &(*bodies)[i].charge) != 4) {
            fprintf(stderr, "Error: Failed to read particle data from %s.\n", filename);
            fclose(file);
            free(*bodies);
            free(*Forces);
            exit(1);
        }
    }

    fclose(file);
    printf("Initialization data loaded from %s with %d particles.\n", filename, *N_PARTICLES);
}

/*
    Main function to run the program
*/
int main(int argc, char* argv[]) {

    int N_DIMENSIONS = 2;
    int seed = 1;
    int N_PARTICLES = 0;
    char term;
    clock_t ts, te;
    char* save_file = NULL;
    char* load_file = NULL;

    // Parse command line arguments
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--save-init") == 0 && i + 1 < argc) {
            save_file = argv[++i];
        } else if (strcmp(argv[i], "--load-init") == 0 && i + 1 < argc) {
            load_file = argv[++i];
        }
    }

    struct body* bodies = NULL;
    struct point* Forces = NULL;

    if (load_file) {
        printf("Loading initialization data from file...\n");
        load_initialization_data(load_file, &bodies, &Forces, &N_PARTICLES);
    } else {
        printf("How many particles?\n");
        if (scanf("%d%c", &N_PARTICLES, &term) != 2 || term != '\n') {
            printf("Failure: Not an integer. Try again\n");
            exit(-1);
        }

        if (N_PARTICLES < 2) {
            printf("Insufficient number of particles %i\n", N_PARTICLES);
            exit(-1);
        }

        bodies = malloc(sizeof(struct body) * N_PARTICLES);
        Forces = malloc(sizeof(struct point) * N_PARTICLES);

        srand(seed);
        for (int i = 0; i < N_PARTICLES; i++) {
            double mass = 5 * ((double)rand() / (double)RAND_MAX);
            double charge = 10 * ((double)rand() / (double)RAND_MAX) - 5;
            struct point p = {.x = 100 * ((double)rand() / (double)RAND_MAX) - 50,
                              .y = 100 * ((double)rand() / (double)RAND_MAX) - 50};

            struct body b = {.mass = mass, .charge = charge, .pos = p};
            Forces[i].x = 0;
            Forces[i].y = 0;
            bodies[i] = b;
        }

        if (save_file) {
            save_initialization_data(save_file, bodies, N_PARTICLES);
        }
    }

    printf("Calculating\n");

    int track = 0; // To keep track of twig numbering
    struct quad* root = newNode(0, 100, 0, 0); // Size of s=100 and point of reference being (0,0)

    ts = clock(); // Start timer
    count(root, bodies, &N_PARTICLES, &track);
    te = clock(); // End timer
    double t = (double)(te - ts) / CLOCKS_PER_SEC; // Bottom-up tree construction time
    printf("Checking queue\n");
    levelorder(root);
    levelorder_force(root, bodies, Forces, &N_PARTICLES);

    char c;
    printf("Do you want to save the data? Y/n \n");
    scanf(" %c", &c);

    if (c == 'Y') {
        printf("Saving bodies data...\n");
        xyt_data_particles(bodies, &N_PARTICLES, t);
        printf("Saving tree data...\n");
        xy_trees(root);
        printf("Done\n");
    } else {
        printf("Continuing\n");
    }

    // Deconstruct the tree
    free(root->b); // As there will always be a pseudobody at 0
    deconstruct_tree(root);
    free(bodies);
    free(Forces);

    printf("Released memory successfully\n");
    printf("Program took %f\n", t);

    return 0;
}

