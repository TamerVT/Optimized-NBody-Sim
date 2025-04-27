/* Polar Barnes–Hut tree for 2-D gravity (depth-first insertion and force walk) */

   #include <stdio.h>
   #include <stdlib.h>
   #include <math.h>
   #include <stdbool.h>
   #include <assert.h>
   
   #define THETA 0.5
   #define G     6.67408e-11           /* m³ kg⁻¹ s⁻²  */
   #define PI    3.14159265358979323846
   
   /* node in polar Barnes–Hut tree */
   typedef struct PolarNode {
       double mass;                      /* total mass in this cell                     */
       double com_xcomp, com_ycomp;      /* centre-of-mass (Cartesian components)       */
       double r_min, r_max;              /* radial bounds                               */
       double t_min, t_max;              /* angular bounds [rad]                        */
       struct PolarNode *child[4];       /* inner/outer × low/high angle                */
   } PolarNode;
   
   /* body in polar input form */
   typedef struct {
       double m, r, theta;
   } Body;

   typedef struct {
    double m;     /* mass */
    double x, y;  /* position */
    double vx, vy;/* velocity (unused here) */
} Body_cartesian;
   
   /* Euclidean distance between two Cartesian points */
   static inline double distance(double x1, double y1, double x2, double y2)
   {
       double dx = x2 - x1, dy = y2 - y1;
       return sqrt(dx*dx + dy*dy);
   }
   
   /* add gravitational force contribution of (m2, x2, y2) on (m1, x1, y1) */
   static void force(double m1, double x1, double y1,
                     double m2, double x2, double y2,
                     double *fx, double *fy)
   {
       double r = distance(x1, y1, x2, y2);
       double f = G * m1 * m2 / (r*r + 1e-9);
       double ang = atan2(y2 - y1, x2 - x1);
       *fx += cos(ang) * f;
       *fy += sin(ang) * f;
   }
   
   /* quadrant of (xcomp,ycomp) relative to node n */
   static int quadrant_polar(const PolarNode *n, double xcomp, double ycomp)
   {
       double r = sqrt(xcomp*xcomp + ycomp*ycomp);
       double theta = atan2(ycomp, xcomp);
       if (theta < 0) theta += 2*PI;
   
       double r_mid = 0.5*(n->r_min + n->r_max);
       double t_mid = 0.5*(n->t_min + n->t_max);
   
       int ri = (r >= r_mid);
       int ti = (theta >= t_mid);
       return ri*2 + ti;                /* 0,1,2,3 as inner-low … outer-high           */
   }
   
   /* bounding box of child quadrant q of node n */
   static void quad_polar_bbox(const PolarNode *n, int q,
                               double *rmin, double *rmax,
                               double *tmin, double *tmax)
   {
       double r_mid = 0.5*(n->r_min + n->r_max);
       double t_mid = 0.5*(n->t_min + n->t_max);
   
       if (q < 2) { *rmin = n->r_min; *rmax = r_mid; }
       else       { *rmin = r_mid;    *rmax = n->r_max; }
   
       if (q % 2 == 0) { *tmin = n->t_min; *tmax = t_mid; }
       else            { *tmin = t_mid;    *tmax = n->t_max; }
   }
   
   /* allocate zero-initialised node */
   static PolarNode *new_pnode(void)
   {
       return calloc(1, sizeof(PolarNode));
   }
   
   /* insert body into polar tree (Cartesian xcomp,ycomp supplied) */
   static void polar_insert(PolarNode *root, double xcomp, double ycomp, double m)
   {
       if (root->mass == 0.0) {                       /* empty cell → store body      */
           root->mass = m;
           root->com_xcomp = xcomp;
           root->com_ycomp = ycomp;
           return;
       }
   
       if (root->child[0] == NULL && root->child[1] == NULL 
            && root->child[2] == NULL && root->child[3] == NULL) {                  /* first subdivision            */
           int oldq = quadrant_polar(root, root->com_xcomp, root->com_ycomp);
           double rmin, rmax, tmin, tmax;
           quad_polar_bbox(root, oldq, &rmin, &rmax, &tmin, &tmax);
   
           PolarNode *c = new_pnode();
           c->r_min = rmin; c->r_max = rmax;
           c->t_min = tmin; c->t_max = tmax;
           root->child[oldq] = c;
           polar_insert(c, root->com_xcomp, root->com_ycomp, root->mass);
       }
   
       int q = quadrant_polar(root, xcomp, ycomp);
       if (root->child[q] == NULL) {
           double rmin, rmax, tmin, tmax;
           quad_polar_bbox(root, q, &rmin, &rmax, &tmin, &tmax);
           PolarNode *c = new_pnode();
           c->r_min = rmin; c->r_max = rmax;
           c->t_min = tmin; c->t_max = tmax;
           root->child[q] = c;
       }
       polar_insert(root->child[q], xcomp, ycomp, m);
   
       double M = root->mass + m;
       root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
       root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
       root->mass = M;
   }
   
   /* compute force on (m, xcomp, ycomp) by walking tree n */
   static void polar_force(PolarNode *n, double xcomp, double ycomp, double m,
                           double *fx, double *fy)
   {
       if (n->mass == 0.0) return;
       if (n->mass == m && n->com_xcomp == xcomp && n->com_ycomp == ycomp) return;
   
       double size = n->r_max - n->r_min;
       double dist = distance(xcomp, ycomp, n->com_xcomp, n->com_ycomp);
   
       if (size/dist < THETA || (n->child[0] == NULL && n->child[1] == NULL
                                    && n->child[2] == NULL && n->child[3] == NULL)) {        /* cell is far enough   */
        // printf("considering body %lf %lf\n", n->com_xcomp, n->com_ycomp); 

           force(m, xcomp, ycomp, n->mass, n->com_xcomp, n->com_ycomp, fx, fy);
       } else {
           for (int i = 0; i < 4; ++i)
               if (n->child[i])
                   polar_force(n->child[i], xcomp, ycomp, m, fx, fy);
       }
   }
   
   static bool verify_tree(const PolarNode *node, const Body_cartesian *bodies, int n_bodies, bool *visited) {
       if (node == NULL) {
           return true; // Null nodes are valid
       }

       bool valid = true; // Track the validity of the current subtree

       if (node->child[0] == NULL && node->child[1] == NULL &&
           node->child[2] == NULL && node->child[3] == NULL) { // Leaf node
           // Check if this leaf node corresponds to a body
           bool found = false;
           for (int i = 0; i < n_bodies; ++i) {
               if (!visited[i] &&
                   fabs(node->com_xcomp - bodies[i].x) < 1e-9 &&
                   fabs(node->com_ycomp - bodies[i].y) < 1e-9 &&
                   fabs(node->mass - bodies[i].m) < 1e-9) {
                   visited[i] = true; // Mark this body as visited
                   found = true;
                   break;
               }
           }
           if (!found) {
               printf("Error: Leaf node at (%lf, %lf) with mass %lf does not match any body.\n",
                      node->com_xcomp, node->com_ycomp, node->mass);
               valid = false; // Mark this subtree as invalid
           }
       }

       // Recursively check all children
       for (int i = 0; i < 4; ++i) {
           if (!verify_tree(node->child[i], bodies, n_bodies, visited)) {
               valid = false; // If any child is invalid, mark this subtree as invalid
           }
       }

       return valid;
   }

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
            printf("Error: Body at (x = %lf, y = %lf) with mass %lf is not included in the tree.\n",
                   bodies[i].x, bodies[i].y, bodies[i].m);
            result = false;
        }
    }

    printf("Tree verification %s\n", result ? "succeeded" : "failed");

    free(visited);
    return result;
}
   
   int main(void)
   {



    Body_cartesian bodies1[] = {
        {1.0, 0.0, 0.0, 0.0, 0.0},
        {1.0, 1.0, 0.0, 0.0, 0.0},
        {1.0, 1.0, 1.0, 0.0, 0.0},
        {1.0, 0.0, 1.0, 0.0, 0.0}
    };
    int n_bodies1 = 4;

    /* --- Test 2: Cluster + Outlier -------------------------- */
    Body_cartesian bodies2[] = {
        { 5.0, 0.05, 0.06, 0.0, 0.0},
        { 4.0, 0.09, 0.02, 0.0, 0.0},
        { 6.0, 0.08, 0.11, 0.0, 0.0},
        { 5.0, 0.03, 0.09, 0.0, 0.0},
        { 4.0, 0.07, 0.05, 0.0, 0.0},
        {40.0, 0.90, 0.80, 0.0, 0.0}
    };
    int n_bodies2 = 6;

    /* --- Test 3: Random 20 ---------------------------------- */
    Body_cartesian bodies3[] = {
        {3.3, 0.639, 0.025, 0, 0}, {6.9, 0.275, 0.224, 0, 0},
        {2.7, 0.736, 0.676, 0, 0}, {4.4, 0.892, 0.086, 0, 0},
        {9.9, 0.422, 0.029, 0, 0}, {8.0, 0.028, 0.218, 0, 0},
        {5.5, 0.367, 0.505, 0, 0}, {9.0, 0.416, 0.026, 0, 0},
        {1.3, 0.045, 0.198, 0, 0}, {7.2, 0.590, 0.602, 0, 0},
        {2.1, 0.607, 0.575, 0, 0}, {8.5, 0.716, 0.513, 0, 0},
        {7.9, 0.005, 0.325, 0, 0}, {1.6, 0.992, 0.093, 0, 0},
        {6.6, 0.828, 0.419, 0, 0}, {2.0, 0.771, 0.437, 0, 0},
        {9.4, 0.633, 0.432, 0, 0}, {4.8, 0.230, 0.437, 0, 0},
        {2.8, 0.368, 0.858, 0, 0}, {1.1, 0.957, 0.094, 0, 0}
    };
    int n_bodies3 = 20;



       /* === Test 1: Square-Corner Quartet ==================================== */
    //    Body bodies1[] = {
    //        {1.0, 0.0,            0.0},          /* (0,0)   */
    //        {1.0, 1.0,            0.0},          /* (1,0)   */
    //        {1.0, sqrt(2.0), PI/4.0},            /* (1,1)   */
    //        {1.0, 1.0,       PI/2.0}             /* (0,1)   */
    //    };
    //    const int n_bodies1 = sizeof bodies1 / sizeof *bodies1;
   
       PolarNode *root1 = new_pnode();
       root1->r_min = 0.0; root1->r_max = sqrt(2.0);
       root1->t_min = 0.0; root1->t_max = 2*PI;
   
       for (int i = 0; i < n_bodies1; ++i) {
        //    double xcomp = bodies1[i].r * cos(bodies1[i].theta);
        //    double ycomp = bodies1[i].r * sin(bodies1[i].theta);
           polar_insert(root1, bodies1[i].x, bodies1[i].y, bodies1[i].m);
       }

         check_tree(root1, bodies1, n_bodies1);
   
       printf("\n=== Test 1: Square-Corner Quartet ===\n");
       for (int i = 0; i < n_bodies1; ++i) {
        //    double xcomp = bodies1[i].r * cos(bodies1[i].theta);
        //    double ycomp = bodies1[i].r * sin(bodies1[i].theta);
           double fx = 0.0, fy = 0.0;
           polar_force(root1, bodies1[i].x, bodies1[i].y, bodies1[i].m, &fx, &fy);
           printf("Body %d: fx = %.3e, fy = %.3e N\n", i, fx, fy);
       }
   
       /* === Test 2: Cluster + Outlier ======================================== */
    //    Body bodies2[] = {
    //        {5.0, 0.0781, 0.8761},  {4.0, 0.0911, 0.2179},
    //        {6.0, 0.1374, 0.9416},  {5.0, 0.0944, 1.2566},
    //        {4.0, 0.0860, 0.6202},  {40.0, 1.2042, 0.7250}
    //    };
    //    const int n_bodies2 = sizeof bodies2 / sizeof *bodies2;
   
       PolarNode *root2 = new_pnode();
       root2->r_min = 0.0; root2->r_max = 1.5;
       root2->t_min = 0.0; root2->t_max = 2*PI;
   
       for (int i = 0; i < n_bodies2; ++i) {
        //    double xcomp = bodies2[i].r * cos(bodies2[i].theta);
        //    double ycomp = bodies2[i].r * sin(bodies2[i].theta);
           polar_insert(root2, bodies2[i].x, bodies2[i].y, bodies2[i].m);
       }

         check_tree(root2, bodies2, n_bodies2);
   
       printf("\n=== Test 2: Cluster + Outlier ===\n");
       for (int i = 0; i < n_bodies2; ++i) {
        //    double xcomp = bodies2[i].r * cos(bodies2[i].theta);
        //    double ycomp = bodies2[i].r * sin(bodies2[i].theta);
           double fx = 0.0, fy = 0.0;
           polar_force(root2, bodies2[i].x, bodies2[i].y, bodies2[i].m, &fx, &fy);
           printf("Body %d: fx = %.3e, fy = %.3e N\n", i, fx, fy);
       }
   
       /* === Test 3: Random 20 =============================================== */
    //    Body bodies3[] = {
    //        {3.3, 0.639, 0.039}, {6.9, 0.357, 0.688},
    //        {2.7, 1.006, 0.743}, {4.4, 0.898, 0.096},
    //        {9.9, 0.423, 0.069}, {8.0, 0.220, 1.446},
    //        {5.5, 0.609, 0.946}, {9.0, 0.417, 0.063},
    //        {1.3, 0.203, 1.352}, {7.2, 0.820, 0.797},
    //        {2.1, 0.824, 0.760}, {8.5, 0.903, 0.623},
    //        {7.9, 0.325, 1.586}, {1.6, 0.996, 0.093},
    //        {6.6, 0.925, 0.468}, {2.0, 0.882, 0.514},
    //        {9.4, 0.755, 0.603}, {4.8, 0.489, 1.082},
    //        {2.8, 0.931, 1.299}, {1.1, 0.960, 0.098}
    //    };
    //    const int n_bodies3 = sizeof bodies3 / sizeof *bodies3;
   
       PolarNode *root3 = new_pnode();
       root3->r_min = 0.0; root3->r_max = 1.5;
       root3->t_min = 0.0; root3->t_max = 2*PI;
   
       for (int i = 0; i < n_bodies3; ++i) {
        //    double xcomp = bodies3[i].r * cos(bodies3[i].theta);
        //    double ycomp = bodies3[i].r * sin(bodies3[i].theta);
           polar_insert(root3, bodies3[i].x, bodies3[i].y, bodies3[i].m);
       }

         check_tree(root3, bodies3, n_bodies3);
   
       printf("\n=== Test 3: Random 20 ===\n");
       for (int i = 0; i < n_bodies3; ++i) {
        //    double xcomp = bodies3[i].r * cos(bodies3[i].theta);
        //    double ycomp = bodies3[i].r * sin(bodies3[i].theta);
           double fx = 0.0, fy = 0.0;
           polar_force(root3, bodies3[i].x, bodies3[i].y, bodies3[i].m, &fx, &fy);
           printf("Body %d: fx = %.3e, fy = %.3e N\n", i, fx, fy);
       }
   
       return 0;
   }
