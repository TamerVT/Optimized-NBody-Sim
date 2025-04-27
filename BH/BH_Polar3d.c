/* Polar Barnes–Hut tree for 2-D gravity (depth-first insertion and force walk) */

   #include <stdio.h>
   #include <stdlib.h>
   #include <math.h>
   #include <assert.h>
   #include <stdbool.h>
   
   #define THETA 0.0         
   #define G     6.67408e-11           /* m³ kg⁻¹ s⁻²  */
   #define PI    3.14159265358979323846 /* why not use M_PI ?*/
   
   /* node in polar Barnes–Hut tree */
   typedef struct PolarNode {
       double mass;                                 /* total mass in this cell                             */
       double com_xcomp, com_ycomp, com_zcomp;      /* centre-of-mass (Cartesian components)               */
       double r_min, r_max;                         /* radial bounds                                       */
       double t_min, t_max;                         /* angular bounds [rad] theta                          */
       double p_min, p_max;                         /* angular bounds [rad] phi                            */
       struct PolarNode *child[8];                  /* inner/outer × low/high angle x upper/lower angle    */
   } PolarNode;
   
   /* body in polar input form */
   typedef struct {
       double m, r, theta, phi;
   } Body;

   typedef struct {
    double m;     /* mass */
    double x, y, z;  /* position */
    double vx, vy;/* velocity (unused here) */
} Body_cartesian;
   
   /* Euclidean distance between two Cartesian points */
   static inline double distance(double x1, double y1, double z1, double x2, double y2, double z2)
   {
       double dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
       return sqrt(dx*dx + dy*dy + dz*dz);
   }
   
   /* add gravitational force contribution of (m2, x2, y2, z2) on (m1, x1, y1, z2) */
   static void force(double m1, double x1, double y1, double z1,
                     double m2, double x2, double y2, double z2,
                     double *fx, double *fy, double *fz)
   {
       double r = distance(x1, y1, z1, x2, y2, z2);
       double f = G * m1 * m2 / (r*r + 1e-9);

       double dx = x2 - x1;
       double dy = y2 - y1;
       double dz = z2 - z1;
   
       double nx = dx / r;
       double ny = dy / r;
       double nz = dz / r;
   
       *fx += nx * f;
       *fy += ny * f;
       *fz += nz * f;

   }
   
   /* quadrant of (xcomp,ycomp) relative to node n */
   static int quadrant_polar(const PolarNode *n, double xcomp, double ycomp, double zcomp)
   {
       double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp);
    //    assert(r > 0 && "r is zero!");
       double theta = 0.0;
       theta = atan2(ycomp, xcomp);
       double phi = acos(zcomp/r);
       if (theta < 0) theta += 2*PI;
       if (phi < 0) phi += 2*PI;
        if(phi < 0)
            printf("phi is %lf.\n", phi);

       //assert(phi >=0);
   
       double r_mid = 0.5*(n->r_min + n->r_max);
       double t_mid = 0.5*(n->t_min + n->t_max);
       double p_mid = 0.5*(n->p_min + n->p_max);
   
       int ri = (r >= r_mid);
       int ti = (theta >= t_mid);
       int pi = (phi >= p_mid);
       return ri*4 + ti*2 + pi;             
   }

   
   /* bounding box of child quadrant q of node n */
   static void quad_polar_bbox(const PolarNode *n, int q,
                               double *rmin, double *rmax,
                               double *tmin, double *tmax,
                               double *pmin, double *pmax)
   {
       double r_mid = 0.5*(n->r_min + n->r_max);
       double t_mid = 0.5*(n->t_min + n->t_max);
       double p_mid = 0.5*(n->p_min + n->p_max);
   
       if (q < 4) { *rmin = n->r_min; *rmax = r_mid; }
       else       { *rmin = r_mid;    *rmax = n->r_max; }
   
       if (q % 4 < 2) { *tmin = n->t_min; *tmax = t_mid; }
       else            { *tmin = t_mid;    *tmax = n->t_max; }

       if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
       else            { *pmin = p_mid;    *pmax = n->p_max; }

   }
   
   /* allocate zero-initialised node */
   static PolarNode *new_pnode(void)
   {
       return calloc(1, sizeof(PolarNode));
   }
   
   /* insert body into polar tree (Cartesian xcomp,ycomp supplied) */
   static void polar_insert(PolarNode *root, double xcomp, double ycomp, double zcomp, double m)
   {
       if (root->mass == 0.0) {                       /* empty cell → store body      */
           root->mass = m;
           root->com_xcomp = xcomp;
           root->com_ycomp = ycomp;
           root->com_zcomp = zcomp;
           return;
       }
   
       if (root->child[0] == NULL
            && root->child[1] == NULL
            && root->child[2] == NULL
            && root->child[3] == NULL
            && root->child[4] == NULL
            && root->child[5] == NULL
            && root->child[6] == NULL
            && root->child[7] == NULL) {                  /* first subdivision            */
           int oldq = quadrant_polar(root, root->com_xcomp, root->com_ycomp, root->com_zcomp);
           double rmin, rmax, tmin, tmax, pmin, pmax;
           quad_polar_bbox(root, oldq, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);   
           PolarNode *c = new_pnode();
           c->r_min = rmin; c->r_max = rmax;
           c->t_min = tmin; c->t_max = tmax;
           c->p_min = pmin; c->p_max = pmax;
           root->child[oldq] = c;
   
           polar_insert(c, root->com_xcomp, root->com_ycomp, root->com_zcomp, root->mass);
       }
   
       int q = quadrant_polar(root, xcomp, ycomp, zcomp);
       if (root->child[q] == NULL) {
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox(root, q, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);   
        PolarNode *c = new_pnode();
           c->r_min = rmin; c->r_max = rmax;
           c->t_min = tmin; c->t_max = tmax;
           c->p_min = pmin; c->p_max = pmax;
           root->child[q] = c;
       }
       polar_insert(root->child[q], xcomp, ycomp, zcomp, m);
   
       double M = root->mass + m;
       root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
       root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
       root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
       root->mass = M;
   }
   
   /* compute force on (m, xcomp, ycomp) by walking tree n */
   static void polar_force(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                           double *fx, double *fy, double *fz)
   {
       if (n->mass == 0.0) return;
       if (n->mass == m && n->com_xcomp == xcomp && n->com_ycomp == ycomp && n->com_zcomp == zcomp) return; /* Why do we check for r->mass == m? Does it even matter? */
   
       double size = n->r_max - n->r_min;
       double dist = distance(xcomp, ycomp, zcomp, n->com_xcomp, n->com_ycomp, n->com_zcomp);

       
   
      if (size/dist < THETA || (n->child[0] == NULL
                                && n->child[1] == NULL       /* cell is far enough   */
                                && n->child[2] == NULL
                                && n->child[3] == NULL
                                && n->child[4] == NULL
                                && n->child[5] == NULL
                                && n->child[6] == NULL
                                && n->child[7] == NULL)) { 

        //    printf("considering body %lf %lf %lf %lf\n", n->com_xcomp, n->com_ycomp, n->com_zcomp, n->mass); 
           force(m, xcomp, ycomp, zcomp, n->mass, n->com_xcomp, n->com_ycomp, n->com_zcomp, fx, fy, fz);
       } else {
           for (int i = 0; i < 8; ++i)
               if (n->child[i])
                   polar_force(n->child[i], xcomp, ycomp, zcomp, m, fx, fy, fz);
       }
   }

   /* Helper function to check if a node is a leaf */
static bool is_leaf(const PolarNode *node) {
    for (int i = 0; i < 8; ++i) {
        if (node->child[i] != NULL) {
            return false; // If any child exists, it's not a leaf
        }
    }
    return true;
}

/* Depth-First Search to verify the tree structure */
static bool verify_tree(const PolarNode *node, const Body_cartesian *bodies, int n_bodies, bool *visited) {
    if (node == NULL) {
        return true; // Null nodes are valid
    }

    bool valid = true; // Track the validity of the current subtree

    if (is_leaf(node)) {
        // Check if this leaf node corresponds to a body
        bool found = false;
        for (int i = 0; i < n_bodies; ++i) {
            if (!visited[i] &&
                fabs(node->com_xcomp - bodies[i].x) < 1e-9 &&
                fabs(node->com_ycomp - bodies[i].y) < 1e-9 &&
                fabs(node->com_zcomp - bodies[i].z) < 1e-9 &&
                fabs(node->mass - bodies[i].m) < 1e-9) {
                visited[i] = true; // Mark this body as visited
                found = true;
                break;
            }
        }
        if (!found) {
            printf("Error: Leaf node at (%lf, %lf, %lf) with mass %lf does not match any body.\n",
                   node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
            valid = false; // Mark this subtree as invalid
        }
    }

    // Recursively check all children
    for (int i = 0; i < 8; ++i) {
        if (!verify_tree(node->child[i], bodies, n_bodies, visited)) {
            valid = false; // If any child is invalid, mark this subtree as invalid
        }
    }

    return valid;
}

/* Wrapper function to verify the tree */
bool check_tree(const PolarNode *root, const Body_cartesian *bodies, int n_bodies) {
    bool *visited = calloc(n_bodies, sizeof(bool)); // Track visited bodies
    if (!visited) {
        fprintf(stderr, "Error: Memory allocation failed.\n");
        return false;
    }

    bool result = verify_tree(root, bodies, n_bodies, visited);

    // Check if all bodies were visited
    for (int i = 0; i < n_bodies; ++i) {
        if (!visited[i]) {
            printf("Error: Body at (%lf, %lf, %lf) with mass %lf is not included in the tree.\n",
                   bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m);
            result = false;
        }
    }

    printf("Tree verification %s.\n", result ? "succeeded" : "failed");

    free(visited);
    return result;
}
   
   int main(void)
   {
       /* === Test 1: Square-Corner Quartet ==================================== */
    //    Body bodies1[] = {
    //        {1.0, 0.0, 0.0,           PI/2.0},          /* (0,0)   */
    //        {1.0, 1.0, 0.0,           PI/2.0},          /* (1,0)   */
    //        {1.0, sqrt(2.0), PI/4.0, PI/2.0},            /* (1,1)   */
    //        {1.0, 1.0,      PI/2.0, PI/2.0}             /* (0,1)   */
    //    };
       Body_cartesian bodies1[] = {
        {1.0, 0.0, 0.0, 0.0, 0,0},
        {1.0, 1.0, 0.0, 0.0, 0,0},
        {1.0, 1.0, 1.0, 0.0, 0,0},
        {1.0, 0.0, 1.0, 0.0, 0,0}
    };
       const int n_bodies1 = sizeof bodies1 / sizeof *bodies1;
   
       PolarNode *root1 = new_pnode();
       root1->r_min = 0.0; root1->r_max = sqrt(2.0);
       root1->t_min = 0.0; root1->t_max = 2*PI;
       root1->p_min = 0.0; root1->p_max = PI;
   
       for (int i = 0; i < n_bodies1; ++i) {
        // double xcomp = bodies1[i].r * cos(bodies1[i].theta) * sin(bodies1[i].phi);
        // double ycomp = bodies1[i].r * sin(bodies1[i].theta) * sin(bodies1[i].phi);
        // double zcomp = bodies1[i].r * cos(bodies1[i].phi);
        // zcomp = 0;
        // printf("xcomp = %.3e, ycomp = %.3e, zcomp = %.3e\n", bodies1[i].x, bodies1[i].y, bodies1[i].z);
           polar_insert(root1, bodies1[i].x, bodies1[i].y, bodies1[i].z, bodies1[i].m);
       }

       check_tree(root1, bodies1, n_bodies1);
   
       printf("\n=== Test 1: Square-Corner Quartet ===\n");
       for (int i = 0; i < n_bodies1; ++i) {
        //    double xcomp = bodies1[i].r * cos(bodies1[i].theta) * sin(bodies1[i].phi);
        //    double ycomp = bodies1[i].r * sin(bodies1[i].theta) * sin(bodies1[i].phi);
        //    double zcomp = bodies1[i].r * cos(bodies1[i].phi);
           double fx = 0.0, fy = 0.0, fz = 0.0;
           polar_force(root1, bodies1[i].x, bodies1[i].y, bodies1[i].z, bodies1[i].m, &fx, &fy, &fz);
        //    break;

           printf("Body %d: fx = %.3e, fy = %.3e, fz = %.3e N\n", i, fx, fy, fz);
       }
   
       /* === Test 2: Cluster + Outlier ======================================== */
    //    Body bodies2[] = {
    //        {5.0, 0.0781, 0.8761},  {4.0, 0.0911, 0.2179},
    //        {6.0, 0.1374, 0.9416},  {5.0, 0.0944, 1.2566},
    //        {4.0, 0.0860, 0.6202},  {40.0, 1.2042, 0.7250}
    //    };
    Body_cartesian bodies2[] = {
        { 5.0, 0.05, 0.06, 0.02, 0,0},  // Cluster body 1
        { 4.0, 0.09, 0.02, 0.01, 0,0},  // Cluster body 2
        { 6.0, 0.08, 0.11, 0.03, 0,0},  // Cluster body 3
        { 5.0, 0.03, 0.09, 0.04, 0,0},  // Cluster body 4
        { 4.0, 0.07, 0.05, 0.02, 0,0},  // Cluster body 5
        {40.0, 0.90, 0.80, 0.70, 0,0}   // Outlier body
    };
       const int n_bodies2 = sizeof bodies2 / sizeof *bodies2;
   
       PolarNode *root2 = new_pnode();
       root2->r_min = 0.0; root2->r_max = 1.5;
       root2->t_min = 0.0; root2->t_max = 2*PI;
   
       for (int i = 0; i < n_bodies2; ++i) {
        //    double xcomp = bodies2[i].r * cos(bodies2[i].theta);
        //    double ycomp = bodies2[i].r * sin(bodies2[i].theta);
                // printf("xcomp = %.3e, ycomp = %.3e, zcomp = %.3e\n", bodies2[i].x, bodies2[i].y, bodies2[i].z);

           polar_insert(root2, bodies2[i].x, bodies2[i].y, bodies2[i].z, bodies2[i].m);
       }

        check_tree(root2, bodies2, n_bodies2);
   
       printf("\n=== Test 2: Cluster + Outlier ===\n");
       for (int i = 0; i < n_bodies2; ++i) {
        //    double xcomp = bodies2[i].r * cos(bodies2[i].theta);
        //    double ycomp = bodies2[i].r * sin(bodies2[i].theta);
           double fx = 0.0, fy = 0.0, fz = 0.0;
           polar_force(root2, bodies2[i].x, bodies2[i].y, bodies2[i].z, bodies2[i].m, &fx, &fy, &fz);
           printf("Body %d: fx = %.3e, fy = %.3e, fz = %.3e N\n", i, fx, fy, fz);
       }
   
       /* === Test 3: Random 20 =============================================== */
       Body_cartesian bodies3[] = {
        {3.3, 0.639, 0.025, 0.312, 0,0}, {6.9, 0.275, 0.224, 0.456, 0,0},
        {2.7, 0.736, 0.676, 0.123, 0,0}, {4.4, 0.892, 0.086, 0.789, 0,0},
        {9.9, 0.422, 0.029, 0.654, 0,0}, {8.0, 0.028, 0.218, 0.987, 0,0},
        {5.5, 0.367, 0.505, 0.321, 0,0}, {9.0, 0.416, 0.026, 0.432, 0,0},
        {1.3, 0.045, 0.198, 0.543, 0,0}, {7.2, 0.590, 0.602, 0.654, 0,0},
        {2.1, 0.607, 0.575, 0.765, 0,0}, {8.5, 0.716, 0.513, 0.876, 0,0},
        {7.9, 0.005, 0.325, 0.987, 0,0}, {1.6, 0.992, 0.093, 0.198, 0,0},
        {6.6, 0.828, 0.419, 0.309, 0,0}, {2.0, 0.771, 0.437, 0.420, 0,0},
        {9.4, 0.633, 0.432, 0.531, 0,0}, {4.8, 0.230, 0.437, 0.642, 0,0},
        {2.8, 0.368, 0.858, 0.753, 0,0}, {1.1, 0.957, 0.094, 0.864, 0,0}
    };
       const int n_bodies3 = sizeof bodies3 / sizeof *bodies3;
   
       PolarNode *root3 = new_pnode();
       root3->r_min = 0.0; root3->r_max = 1.5;
       root3->t_min = 0.0; root3->t_max = 2*PI;
       root3->p_min = 0.0; root3->p_max = PI;
   
       for (int i = 0; i < n_bodies3; ++i) {

           polar_insert(root3, bodies3[i].x, bodies3[i].y, bodies3[i].z, bodies3[i].m);
       }

         check_tree(root3, bodies3, n_bodies3);
   
       printf("\n=== Test 3: Random 20 ===\n");
       for (int i = 0; i < n_bodies3; ++i) {

           double fx = 0.0, fy = 0.0, fz = 0.0;
           polar_force(root3, bodies3[i].x, bodies3[i].y, bodies3[i].z, bodies3[i].m, &fx, &fy, &fz);
           printf("Body %d: fx = %.3e, fy = %.3e, fz = %.3e N\n", i, fx, fy, fz);
       }
   
       return 0;
   }
