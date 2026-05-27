#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/stat.h>
#include <sys/types.h>

#define MAX_LINE 4096
#define EPS 1.0e-14

typedef struct {
    double x;
    double y;
    double z;
} Point3;

typedef struct {
    double x1, y1;
    double x2, y2;
} Segment;

typedef struct {
    double x;
    double y;
} CrossPoint;

typedef struct {
    CrossPoint *p;
    int npt;
    int capacity;
} CrossList;

/* ==============================
   関数プロトタイプ宣言
============================== */
void init_cross_list(CrossList *list, int capacity);
int is_same_point(double x1, double y1, double x2, double y2, double tol);
void add_cross_point_unique(CrossList *list, double x, double y, double tol);
void free_cross_list(CrossList *list);

int interpolate_edge(Point3 p1, Point3 p2, double level, double *xc, double *yc);
int build_cell_segments(Point3 p00, Point3 p10, Point3 p11, Point3 p01,
                        double level, Segment seg_out[2], int ii, int jj);
int segment_intersection(double x1, double y1, double x2, double y2,
                         double x3, double y3, double x4, double y4,
                         double *xc, double *yc);
void find_cross_in_one_cell(Point3 q00, Point3 q10, Point3 q11, Point3 q01,
                            Point3 s00, Point3 s10, Point3 s11, Point3 s01,
                            double level, CrossList *cross, int ii, int jj);
void extract_cross_points_direct(int nx, int ny,
                                 double **x, double **y,
                                 double **z22, double **z14,
                                 double level, CrossList *cross);

double **alloc_2d_double(int nx, int ny);
void free_2d_double(double **a);
int count_valid_lines(const char *filename);
int parse_xy_z14_z22_from_line(const char *line,
                               double *x, double *y,
                               double *z14, double *z22);
void read_grid_file(const char *filename,
                    double ***x_out, double ***y_out,
                    double ***z14_out, double ***z22_out,
                    int *nx_out, int *ny_out);

void write_cross_points_as_dat(const char *filename, CrossList *cross);

/* ==============================
   CrossList
============================== */
void init_cross_list(CrossList *list, int capacity)
{
    list->p = (CrossPoint *)malloc(sizeof(CrossPoint) * capacity);
    if (list->p == NULL) {
        fprintf(stderr, "memory allocation failed in init_cross_list\n");
        exit(EXIT_FAILURE);
    }
    list->npt = 0;
    list->capacity = capacity;
}

int is_same_point(double x1, double y1, double x2, double y2, double tol)
{
    return (fabs(x1 - x2) < tol && fabs(y1 - y2) < tol);
}

void add_cross_point_unique(CrossList *list, double x, double y, double tol)
{
    int i;

    for (i = 0; i < list->npt; i++) {
        if (is_same_point(list->p[i].x, list->p[i].y, x, y, tol)) {
            return;
        }
    }

    if (list->npt >= list->capacity) {
        int newcap = (list->capacity > 0) ? list->capacity * 2 : 16;
        CrossPoint *tmp = (CrossPoint *)realloc(list->p, sizeof(CrossPoint) * newcap);
        if (tmp == NULL) {
            fprintf(stderr, "memory allocation failed in add_cross_point_unique\n");
            exit(EXIT_FAILURE);
        }
        list->p = tmp;
        list->capacity = newcap;
    }

    list->p[list->npt].x = x;
    list->p[list->npt].y = y;
    list->npt++;
}

void free_cross_list(CrossList *list)
{
    free(list->p);
    list->p = NULL;
    list->npt = 0;
    list->capacity = 0;
}

/* ==============================
   2点間の level 交点
============================== */
int interpolate_edge(Point3 p1, Point3 p2, double level, double *xc, double *yc)
{
    double z1 = p1.z - level;
    double z2 = p2.z - level;

    if (fabs(z1) < EPS && fabs(z2) < EPS) {
        return 0;
    }

    if (fabs(z1) < EPS) {
        *xc = p1.x;
        *yc = p1.y;
        return 1;
    }

    if (fabs(z2) < EPS) {
        *xc = p2.x;
        *yc = p2.y;
        return 1;
    }

    if (z1 * z2 > 0.0) {
        return 0;
    }

    {
        double t = (level - p1.z) / (p2.z - p1.z);
        *xc = p1.x + t * (p2.x - p1.x);
        *yc = p1.y + t * (p2.y - p1.y);
    }

    return 1;
}

/* ==============================
   1セル内の contour 線分を返す
   seg_out は最大2本
   戻り値: 線分本数
============================== */
int build_cell_segments(Point3 p00, Point3 p10, Point3 p11, Point3 p01,
                        double level, Segment seg_out[2], int ii, int jj)
{
    double xint[4], yint[4];
    int hit[4];
    int nint = 0;
    int i;

    hit[0] = interpolate_edge(p00, p10, level, &xint[0], &yint[0]); /* 下 */
    hit[1] = interpolate_edge(p10, p11, level, &xint[1], &yint[1]); /* 右 */
    hit[2] = interpolate_edge(p11, p01, level, &xint[2], &yint[2]); /* 上 */
    hit[3] = interpolate_edge(p01, p00, level, &xint[3], &yint[3]); /* 左 */

    for (i = 0; i < 4; i++) {
        if (hit[i]) nint++;
    }

    if (nint == 0) {
        return 0;
    }

    if (nint == 2) {
        double px[2], py[2];
        int k = 0;

        for (i = 0; i < 4; i++) {
            if (hit[i]) {
                px[k] = xint[i];
                py[k] = yint[i];
                k++;
            }
        }

        seg_out[0].x1 = px[0];
        seg_out[0].y1 = py[0];
        seg_out[0].x2 = px[1];
        seg_out[0].y2 = py[1];
        return 1;
    }

    if (nint == 4) {
        double zc = 0.25 * (p00.z + p10.z + p11.z + p01.z);

        if (zc > level) {
            seg_out[0].x1 = xint[0];
            seg_out[0].y1 = yint[0];
            seg_out[0].x2 = xint[3];
            seg_out[0].y2 = yint[3];

            seg_out[1].x1 = xint[1];
            seg_out[1].y1 = yint[1];
            seg_out[1].x2 = xint[2];
            seg_out[1].y2 = yint[2];
        } else {
            seg_out[0].x1 = xint[0];
            seg_out[0].y1 = yint[0];
            seg_out[0].x2 = xint[1];
            seg_out[0].y2 = yint[1];

            seg_out[1].x1 = xint[2];
            seg_out[1].y1 = yint[2];
            seg_out[1].x2 = xint[3];
            seg_out[1].y2 = yint[3];
        }
        return 2;
    }

    if (nint == 1 || nint == 3) {
        printf("WARNING: degenerate contour cell at ii=%d jj=%d (nint=%d)\n",
               ii, jj, nint);
        return 0;
    }

    return 0;
}

/* ==============================
   2線分の交点
============================== */
int segment_intersection(double x1, double y1, double x2, double y2,
                         double x3, double y3, double x4, double y4,
                         double *xc, double *yc)
{
    double dx1 = x2 - x1;
    double dy1 = y2 - y1;
    double dx2 = x4 - x3;
    double dy2 = y4 - y3;
    double den = dx1 * dy2 - dy1 * dx2;

    if (fabs(den) < EPS) {
        return 0;
    }

    {
        double rx = x3 - x1;
        double ry = y3 - y1;
        double s = (rx * dy2 - ry * dx2) / den;
        double t = (rx * dy1 - ry * dx1) / den;

        if (s < -EPS || s > 1.0 + EPS || t < -EPS || t > 1.0 + EPS) {
            return 0;
        }

        *xc = x1 + s * dx1;
        *yc = y1 + s * dy1;
    }

    return 1;
}

/* ==============================
   1セル内で z14=0 と z22=0 の交点を抽出
============================== */
void find_cross_in_one_cell(Point3 q00, Point3 q10, Point3 q11, Point3 q01,
                            Point3 s00, Point3 s10, Point3 s11, Point3 s01,
                            double level, CrossList *cross, int ii, int jj)
{
    Segment seg_q[2], seg_s[2];
    int nq, ns;
    int a, b;
    double tol = 1.0e-10;

    nq = build_cell_segments(q00, q10, q11, q01, level, seg_q, ii, jj);
    if (nq == 0) return;

    ns = build_cell_segments(s00, s10, s11, s01, level, seg_s, ii, jj);
    if (ns == 0) return;

    for (a = 0; a < nq; a++) {
        for (b = 0; b < ns; b++) {
            double xc, yc;
            if (segment_intersection(seg_q[a].x1, seg_q[a].y1,
                                     seg_q[a].x2, seg_q[a].y2,
                                     seg_s[b].x1, seg_s[b].y1,
                                     seg_s[b].x2, seg_s[b].y2,
                                     &xc, &yc)) {
                add_cross_point_unique(cross, xc, yc, tol);
            }
        }
    }
}

/* ==============================
   格子全体から CrossList のみ抽出
============================== */
void extract_cross_points_direct(int nx, int ny,
                                 double **x, double **y,
                                 double **z22, double **z14,
                                 double level, CrossList *cross)
{
    int i, j;

    for (j = 0; j < ny - 1; j++) {
        for (i = 0; i < nx - 1; i++) {
            Point3 q00, q10, q11, q01;
            Point3 s00, s10, s11, s01;
            double qmin, qmax, smin, smax;

            q00.x = x[i][j];
            q00.y = y[i][j];
            q00.z = z22[i][j];

            q10.x = x[i+1][j];
            q10.y = y[i+1][j];
            q10.z = z22[i+1][j];

            q11.x = x[i+1][j+1];
            q11.y = y[i+1][j+1];
            q11.z = z22[i+1][j+1];

            q01.x = x[i][j+1];
            q01.y = y[i][j+1];
            q01.z = z22[i][j+1];

            s00.x = x[i][j];
            s00.y = y[i][j];
            s00.z = z14[i][j];

            s10.x = x[i+1][j];
            s10.y = y[i+1][j];
            s10.z = z14[i+1][j];

            s11.x = x[i+1][j+1];
            s11.y = y[i+1][j+1];
            s11.z = z14[i+1][j+1];

            s01.x = x[i][j+1];
            s01.y = y[i][j+1];
            s01.z = z14[i][j+1];

            qmin = fmin(fmin(q00.z, q10.z), fmin(q11.z, q01.z));
            qmax = fmax(fmax(q00.z, q10.z), fmax(q11.z, q01.z));
            smin = fmin(fmin(s00.z, s10.z), fmin(s11.z, s01.z));
            smax = fmax(fmax(s00.z, s10.z), fmax(s11.z, s01.z));

            if (!(qmin <= level && qmax >= level)) {
                continue;
            }
            if (!(smin <= level && smax >= level)) {
                continue;
            }

            find_cross_in_one_cell(q00, q10, q11, q01,
                                   s00, s10, s11, s01,
                                   level, cross, i, j);
        }
    }
}

/* ==============================
   x,y,z 配列を動的確保
============================== */
double **alloc_2d_double(int nx, int ny)
{
    int i;
    double **a = (double **)malloc(nx * sizeof(double *));
    if (a == NULL) {
        fprintf(stderr, "malloc failed for row pointers\n");
        exit(EXIT_FAILURE);
    }

    a[0] = (double *)malloc(nx * ny * sizeof(double));
    if (a[0] == NULL) {
        fprintf(stderr, "malloc failed for data block\n");
        exit(EXIT_FAILURE);
    }

    for (i = 1; i < nx; i++) {
        a[i] = a[0] + i * ny;
    }

    return a;
}

void free_2d_double(double **a)
{
    if (a != NULL) {
        free(a[0]);
        free(a);
    }
}

/* ==============================
   入力ファイルの行数確認
============================== */
int count_valid_lines(const char *filename)
{
    FILE *fp;
    char line[MAX_LINE];
    int count = 0;

    fp = fopen(filename, "r");
    if (fp == NULL) {
        fprintf(stderr, "cannot open %s\n", filename);
        exit(EXIT_FAILURE);
    }

    while (fgets(line, sizeof(line), fp) != NULL) {
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;
        count++;
    }

    fclose(fp);
    return count;
}

/* ==============================
   1行から必要列(1,2,14,22)を読む
   1-indexed columns を想定
============================== */
int parse_xy_z14_z22_from_line(const char *line,
                               double *x, double *y,
                               double *z14, double *z22)
{
    char buf[MAX_LINE];
    char *token;
    char *saveptr = NULL;
    int col = 0;
    int got1 = 0, got2 = 0, got14 = 0, got22 = 0;

    strncpy(buf, line, MAX_LINE - 1);
    buf[MAX_LINE - 1] = '\0';

    token = strtok_r(buf, " \t\r\n", &saveptr);
    while (token != NULL) {
        double val;
        char *endptr;

        col++;
        val = strtod(token, &endptr);
        if (endptr == token) {
            return 0;
        }

        if (col == 1) {
            *x = val;
            got1 = 1;
        } else if (col == 2) {
            *y = val;
            got2 = 1;
        } else if (col == 14) {
            *z14 = val;
            got14 = 1;
        } else if (col == 22) {
            *z22 = val;
            got22 = 1;
        }

        token = strtok_r(NULL, " \t\r\n", &saveptr);
    }

    return (got1 && got2 && got14 && got22);
}

/* ==============================
   ifile u 1:2:($14), 1:2:($22) 的に読み込む
   行の並びは
   xが速く変わり、yが一定ごとに1ブロック
   を想定
============================== */
void read_grid_file(const char *filename,
                    double ***x_out, double ***y_out,
                    double ***z14_out, double ***z22_out,
                    int *nx_out, int *ny_out)
{
    FILE *fp;
    char line[MAX_LINE];
    double *xline, *yline, *z14line, *z22line;
    int nline, nread;
    int i;

    nline = count_valid_lines(filename);
    if (nline <= 0) {
        fprintf(stderr, "no valid data lines in %s\n", filename);
        exit(EXIT_FAILURE);
    }

    xline   = (double *)malloc(nline * sizeof(double));
    yline   = (double *)malloc(nline * sizeof(double));
    z14line = (double *)malloc(nline * sizeof(double));
    z22line = (double *)malloc(nline * sizeof(double));
    if (xline == NULL || yline == NULL || z14line == NULL || z22line == NULL) {
        fprintf(stderr, "malloc failed for line buffers\n");
        exit(EXIT_FAILURE);
    }

    fp = fopen(filename, "r");
    if (fp == NULL) {
        fprintf(stderr, "cannot open %s\n", filename);
        exit(EXIT_FAILURE);
    }

    nread = 0;
    while (fgets(line, sizeof(line), fp) != NULL) {
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;

        if (!parse_xy_z14_z22_from_line(line,
                                        &xline[nread], &yline[nread],
                                        &z14line[nread], &z22line[nread])) {
            fprintf(stderr, "failed to parse line %d in %s\n", nread + 1, filename);
            exit(EXIT_FAILURE);
        }
        nread++;
    }
    fclose(fp);

    if (nread != nline) {
        fprintf(stderr, "line count mismatch\n");
        exit(EXIT_FAILURE);
    }

    {
        double y0 = yline[0];
        int nx = 1;
        int ny;
        double **x, **y, **z14, **z22;
        int idx, j;

        while (nx < nline && fabs(yline[nx] - y0) < EPS) {
            nx++;
        }

        if (nx <= 1) {
            fprintf(stderr, "failed to determine nx from file ordering\n");
            exit(EXIT_FAILURE);
        }

        if (nline % nx != 0) {
            fprintf(stderr, "nline=%d is not divisible by nx=%d\n", nline, nx);
            exit(EXIT_FAILURE);
        }

        ny = nline / nx;

        x   = alloc_2d_double(nx, ny);
        y   = alloc_2d_double(nx, ny);
        z14 = alloc_2d_double(nx, ny);
        z22 = alloc_2d_double(nx, ny);

        idx = 0;
        for (j = 0; j < ny; j++) {
            for (i = 0; i < nx; i++) {
                x[i][j]   = xline[idx];
                y[i][j]   = yline[idx];
                z14[i][j] = z14line[idx];
                z22[i][j] = z22line[idx];
                idx++;
            }
        }

        *x_out   = x;
        *y_out   = y;
        *z14_out = z14;
        *z22_out = z22;
        *nx_out  = nx;
        *ny_out  = ny;
    }

    free(xline);
    free(yline);
    free(z14line);
    free(z22line);
}

/* ==============================
   交点を .dat 出力
============================== */
void write_cross_points_as_dat(const char *filename, CrossList *cross)
{
    FILE *fp;
    int i;

    fp = fopen(filename, "w");
    if (fp == NULL) {
        fprintf(stderr, "cannot open %s for writing\n", filename);
        exit(EXIT_FAILURE);
    }

    for (i = 0; i < cross->npt; i++) {
        fprintf(fp, "%.15e %.15e\n", cross->p[i].x, cross->p[i].y);
    }

    fclose(fp);
}

/* ==============================
   main
============================== */
int main(int argc, char *argv[])
{
    int nn;
    double level = 0.0;

    char ifile[512];
    char cross_name[512];

    double **x, **y, **z14, **z22;
    int nx, ny;

    CrossList cross;

    const char *base_dir =
        "../../../09_particle_surface_force/arithmetic/20260402_modi_angle/results/csv/"
        "Zhang2_bicg_mu8.79e-01Nx192Ny64dT1.00e-03";

    (void)argc;
    (void)argv;

    system("mkdir -p ../../../cont_dat");

    for (nn = 0; nn < 101; nn++) {
        snprintf(ifile, sizeof(ifile), "%s/test2d_005s_%06d.csv", base_dir, nn);

        snprintf(cross_name, sizeof(cross_name),
                 "../../../cont_dat/cross_%d.dat", nn);

        read_grid_file(ifile, &x, &y, &z14, &z22, &nx, &ny);

        printf("read file: %s\n", ifile);
        printf("nx = %d, ny = %d\n", nx, ny);
        printf("output cross = %s\n", cross_name);

        init_cross_list(&cross, 32);
        extract_cross_points_direct(nx, ny, x, y, z22, z14, level, &cross);
        write_cross_points_as_dat(cross_name, &cross);

        printf("number of cross points = %d\n", cross.npt);
        printf("\n");

        free_cross_list(&cross);

        free_2d_double(x);
        free_2d_double(y);
        free_2d_double(z14);
        free_2d_double(z22);
    }

    return 0;
}