#ifndef BODY_H
#define BODY_H

/* body in polar input form */
typedef struct {
    double m, r, theta, phi;
} Body;

typedef struct {
    double m;     /* mass */
    double x, y, z;  /* position */
    //double vx, vy;/* velocity (unused here) */
} Body_cartesian;

#endif // BODY_H
