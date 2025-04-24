/* Barnes–Hut quadtree for 2-D gravity (depth-first insertion and force walk)  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define THETA 0.5
#define G     6.67408e-11          /* m^3 kg⁻¹ s⁻² */

/* ---------------------------- data structures ---------------------------- */

typedef struct Node {
    double mass;                  /* total mass in this cell                */
    double com[2];                /* center-of-mass (x,y)                    */
    double bbox[4];               /* (xmin, xmax, ymin, ymax)                */
    struct Node *child[4];        /* NW, NE, SE, SW                          */
} Node;

typedef struct {
    double m;
    double x, y;
    double vx, vy;
} Body;

/* ------------------------------ utilities -------------------------------- */

static inline double distance(double x1, double y1, double x2, double y2)
{
    double dx = x2 - x1, dy = y2 - y1;
    return sqrt(dx * dx + dy * dy);
}

static void force(double m1, double x1, double y1,
                  double m2, double x2, double y2,
                  double *fx, double *fy)
{
    double r   = distance(x1, y1, x2, y2);
    double f   = G * m1 * m2 / (r * r + 1e-9);   /* softening */
    double ang = atan2(y2 - y1, x2 - x1);
    *fx += cos(ang) * f;
    *fy += sin(ang) * f;
}

/* quadrant index: 0-NW, 1-NE, 2-SE, 3-SW */
static int quadrant(const double b[4], double x, double y)
{
    double xm = 0.5 * (b[0] + b[1]);
    double ym = 0.5 * (b[2] + b[3]);
    if (y >= ym) return (x <= xm) ? 0 : 1;
    return (x >= xm) ? 2 : 3;
}

/* bounding box of a sub-quadrant */
static void quad_bbox(const double b[4], int q, double out[4])
{
    double xm = 0.5 * (b[0] + b[1]);
    double ym = 0.5 * (b[2] + b[3]);
    switch (q) {
        case 0: out[0] = b[0]; out[1] = xm; out[2] = ym; out[3] = b[3]; break;
        case 1: out[0] = xm;   out[1] = b[1]; out[2] = ym; out[3] = b[3]; break;
        case 2: out[0] = xm;   out[1] = b[1]; out[2] = b[2]; out[3] = ym; break;
        case 3: out[0] = b[0]; out[1] = xm; out[2] = b[2]; out[3] = ym; break;
    }
}

/* allocate and zero a new node */
static Node *new_node(void)
{
    Node *n = calloc(1, sizeof(Node));
    n->mass = 0.0;
    return n;
}

/* ---------------------------- quadtree insert ---------------------------- */

void quad_insert(Node *r, double x, double y, double m)
{
    if (r->mass == 0.0) {                 /* empty cell → store body         */
        r->mass      = m;
        r->com[0]    = x;
        r->com[1]    = y;
        return;
    }

    /* internal or leaf: update COM and recurse into correct child          */
    if (r->child[0] == NULL) {            /* leaf: split first time          */
        double bx[4];
        int oldq = quadrant(r->bbox, r->com[0], r->com[1]);
        quad_bbox(r->bbox, oldq, bx);
        r->child[oldq]       = new_node();
        for (int i = 0; i < 4; ++i) r->child[oldq]->bbox[i] = bx[i];
        quad_insert(r->child[oldq], r->com[0], r->com[1], r->mass);
    }

    int q = quadrant(r->bbox, x, y);
    if (r->child[q] == NULL) {
        double bx[4];
        quad_bbox(r->bbox, q, bx);
        r->child[q] = new_node();
        for (int i = 0; i < 4; ++i) r->child[q]->bbox[i] = bx[i];
    }
    quad_insert(r->child[q], x, y, m);

    /* update aggregate mass and COM                                         */
    r->com[0] = (r->com[0] * r->mass + x * m) / (r->mass + m);
    r->com[1] = (r->com[1] * r->mass + y * m) / (r->mass + m);
    r->mass  += m;
}

/* ----------------------------- force walk -------------------------------- */

void compute_force(Node *r, double x, double y, double m, double *fx, double *fy)
{
    if (r->mass == 0.0) return;
    if (r->mass == m && r->com[0] == x && r->com[1] == y) return;

    double size = r->bbox[1] - r->bbox[0];
    double dist = distance(x, y, r->com[0], r->com[1]);

    if (size / dist < THETA || r->child[0] == NULL) {
        force(m, x, y, r->mass, r->com[0], r->com[1], fx, fy);
    } else {
        for (int i = 0; i < 4; ++i)
            if (r->child[i]) compute_force(r->child[i], x, y, m, fx, fy);
    }
}

/* ------------------------------- driver ---------------------------------- */

int main(void)
{
    /* ==================== tests ==================== */

    /* --- Test 1: Square-corner quartet --------------------- */
    Body bodies1[] = {
        {1.0, 0.0, 0.0, 0.0, 0.0},
        {1.0, 1.0, 0.0, 0.0, 0.0},
        {1.0, 1.0, 1.0, 0.0, 0.0},
        {1.0, 0.0, 1.0, 0.0, 0.0}
    };
    int n_bodies1 = 4;

    /* --- Test 2: Cluster + Outlier -------------------------- */
    Body bodies2[] = {
        { 5.0, 0.05, 0.06, 0.0, 0.0},
        { 4.0, 0.09, 0.02, 0.0, 0.0},
        { 6.0, 0.08, 0.11, 0.0, 0.0},
        { 5.0, 0.03, 0.09, 0.0, 0.0},
        { 4.0, 0.07, 0.05, 0.0, 0.0},
        {40.0, 0.90, 0.80, 0.0, 0.0}
    };
    int n_bodies2 = 6;

    /* --- Test 3: Random 20 ---------------------------------- */
    Body bodies3[] = {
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


    /* --- Test 1: Square-Corner Quartet --- */
    printf("\n=== Test 1: Square-Corner Quartet ===\n");
    Node *root1 = new_node();
    root1->bbox[0] = 0.0; root1->bbox[1] = 1.0;
    root1->bbox[2] = 0.0; root1->bbox[3] = 1.0;
    for (int i = 0; i < n_bodies1; ++i)
        quad_insert(root1, bodies1[i].x, bodies1[i].y, bodies1[i].m);
    for (int i = 0; i < n_bodies1; ++i) {
        double fx = 0.0, fy = 0.0;
        compute_force(root1, bodies1[i].x, bodies1[i].y, bodies1[i].m, &fx, &fy);
        printf("Body %d: fx = %.3e, fy = %.3e N\n", i, fx, fy);
    }

    /* --- Test 2: Cluster + Outlier --- */
    printf("\n=== Test 2: Cluster + Outlier ===\n");
    Node *root2 = new_node();
    root2->bbox[0] = 0.0; root2->bbox[1] = 1.0;
    root2->bbox[2] = 0.0; root2->bbox[3] = 1.0;
    for (int i = 0; i < n_bodies2; ++i)
        quad_insert(root2, bodies2[i].x, bodies2[i].y, bodies2[i].m);
    for (int i = 0; i < n_bodies2; ++i) {
        double fx = 0.0, fy = 0.0;
        compute_force(root2, bodies2[i].x, bodies2[i].y, bodies2[i].m, &fx, &fy);
        printf("Body %d: fx = %.3e, fy = %.3e N\n", i, fx, fy);
    }

    /* --- Test 3: Random 20 --- */
    printf("\n=== Test 3: Random 20 ===\n");
    Node *root3 = new_node();
    root3->bbox[0] = 0.0; root3->bbox[1] = 1.0;
    root3->bbox[2] = 0.0; root3->bbox[3] = 1.0;
    for (int i = 0; i < n_bodies3; ++i)
        quad_insert(root3, bodies3[i].x, bodies3[i].y, bodies3[i].m);
    for (int i = 0; i < n_bodies3; ++i) {
        double fx = 0.0, fy = 0.0;
        compute_force(root3, bodies3[i].x, bodies3[i].y, bodies3[i].m, &fx, &fy);
        printf("Body %d: fx = %.3e, fy = %.3e N\n", i, fx, fy);
    }

    return 0;
                                          
}
