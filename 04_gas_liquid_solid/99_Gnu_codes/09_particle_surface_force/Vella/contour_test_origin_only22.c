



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
    Segment *seg;
    int nseg;
    int capacity;
} SegmentList;

/*==============================
  SegmentList
==============================*/
void init_segment_list(SegmentList *list, int capacity)
{
    list->seg = (Segment *)malloc(sizeof(Segment) * capacity);
    if (list->seg == NULL) {
        fprintf(stderr, "memory allocation failed in init_segment_list\n");
        exit(EXIT_FAILURE);
    }
    list->nseg = 0;
    list->capacity = capacity;
}

void add_segment(SegmentList *list, double x1, double y1, double x2, double y2)
{
    if (list->nseg >= list->capacity) {
        int newcap = list->capacity * 2;
        Segment *tmp = (Segment *)realloc(list->seg, sizeof(Segment) * newcap);
        if (tmp == NULL) {
            fprintf(stderr, "memory allocation failed in add_segment\n");
            exit(EXIT_FAILURE);
        }
        list->seg = tmp;
        list->capacity = newcap;
    }

    list->seg[list->nseg].x1 = x1;
    list->seg[list->nseg].y1 = y1;
    list->seg[list->nseg].x2 = x2;
    list->seg[list->nseg].y2 = y2;
    list->nseg++;
}

void free_segment_list(SegmentList *list)
{
    free(list->seg);
    list->seg = NULL;
    list->nseg = 0;
    list->capacity = 0;
}

/*==============================
  2点間の level 交点
==============================*/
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

/*==============================
  1セルの contour 抽出
==============================*/
void contour_one_cell(Point3 p00, Point3 p10, Point3 p11, Point3 p01,
                      double level, SegmentList *list, int ii, int jj)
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
        return;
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
        add_segment(list, px[0], py[0], px[1], py[1]);
        return;
    }

    if (nint == 4) {
        double zc = 0.25 * (p00.z + p10.z + p11.z + p01.z);

        if (zc > level) {
            add_segment(list, xint[0], yint[0], xint[3], yint[3]);
            add_segment(list, xint[1], yint[1], xint[2], yint[2]);
        } else {
            add_segment(list, xint[0], yint[0], xint[1], yint[1]);
            add_segment(list, xint[2], yint[2], xint[3], yint[3]);
        }
        return;
    }

    if (nint == 3) {
        double px[3], py[3];
        int k = 0;

        printf("\nWARNING: nint == 3 at cell (ii=%d, jj=%d)\n", ii, jj);
        printf("p00.z=% .6e p10.z=% .6e p11.z=% .6e p01.z=% .6e\n",
               p00.z, p10.z, p11.z, p01.z);
        printf("hit = [%d %d %d %d]\n", hit[0], hit[1], hit[2], hit[3]);

        for (i = 0; i < 4; i++) {
            if (hit[i]) {
                printf("edge %d: x=% .6e y=% .6e\n", i, xint[i], yint[i]);
                px[k] = xint[i];
                py[k] = yint[i];
                k++;
            }
        }

        add_segment(list, px[0], py[0], px[1], py[1]);
        return;
    }

    if (nint == 1) {
        printf("\nWARNING: nint == 1 at cell (ii=%d, jj=%d)\n", ii, jj);
        printf("p00.z=% .6e p10.z=% .6e p11.z=% .6e p01.z=% .6e\n",
               p00.z, p10.z, p11.z, p01.z);
        printf("hit = [%d %d %d %d]\n", hit[0], hit[1], hit[2], hit[3]);

        for (i = 0; i < 4; i++) {
            if (hit[i]) {
                printf("edge %d: x=% .6e y=% .6e\n", i, xint[i], yint[i]);
            }
        }
        return;
    }
}

/*==============================
  x,y,z 配列を動的確保
==============================*/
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

/*==============================
  入力ファイルの行数・列数の確認
==============================*/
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

/*==============================
  1行から必要列(1,2,22)を読む
  1-indexed columns を想定
==============================*/
int parse_xyz_from_line(const char *line, double *x, double *y, double *z)
{
    char buf[MAX_LINE];
    char *token;
    char *saveptr = NULL;
    int col = 0;
    int got1 = 0, got2 = 0, got22 = 0;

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
        } else if (col == 22) {
            *z = val;
            got22 = 1;
        }

        token = strtok_r(NULL, " \t\r\n", &saveptr);
    }

    return (got1 && got2 && got22);
}

/*==============================
  ifile u 1:2:($22) 的に読み込む
  行の並びは
    xが速く変わり、yが一定ごとに1ブロック
  を想定
==============================*/
void read_grid_file(const char *filename,
                    double ***x_out, double ***y_out, double ***z_out,
                    int *nx_out, int *ny_out)
{
    FILE *fp;
    char line[MAX_LINE];
    double *xline, *yline, *zline;
    int nline, nread;
    int i;

    nline = count_valid_lines(filename);
    if (nline <= 0) {
        fprintf(stderr, "no valid data lines in %s\n", filename);
        exit(EXIT_FAILURE);
    }

    xline = (double *)malloc(nline * sizeof(double));
    yline = (double *)malloc(nline * sizeof(double));
    zline = (double *)malloc(nline * sizeof(double));
    if (xline == NULL || yline == NULL || zline == NULL) {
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

        if (!parse_xyz_from_line(line, &xline[nread], &yline[nread], &zline[nread])) {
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

    /* nx を推定: 最初の y が変わるまで */
    {
        double y0 = yline[0];
        int nx = 1;
        int ny;
        double **x, **y, **z;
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

        x = alloc_2d_double(nx, ny);
        y = alloc_2d_double(nx, ny);
        z = alloc_2d_double(nx, ny);

        idx = 0;
        for (j = 0; j < ny; j++) {
            for (i = 0; i < nx; i++) {
                x[i][j] = xline[idx];
                y[i][j] = yline[idx];
                z[i][j] = zline[idx];
                idx++;
            }
        }

        *x_out = x;
        *y_out = y;
        *z_out = z;
        *nx_out = nx;
        *ny_out = ny;
    }

    free(xline);
    free(yline);
    free(zline);
}

/*==============================
  格子全体から contour 抽出
==============================*/
void extract_contour(int nx, int ny,
                     double **x, double **y, double **phi,
                     double level, SegmentList *list)
{
    int i, j;

    for (j = 0; j < ny - 1; j++) {
        for (i = 0; i < nx - 1; i++) {
            Point3 p00, p10, p11, p01;

            p00.x = x[i][j];
            p00.y = y[i][j];
            p00.z = phi[i][j];

            p10.x = x[i+1][j];
            p10.y = y[i+1][j];
            p10.z = phi[i+1][j];

            p11.x = x[i+1][j+1];
            p11.y = y[i+1][j+1];
            p11.z = phi[i+1][j+1];

            p01.x = x[i][j+1];
            p01.y = y[i][j+1];
            p01.z = phi[i][j+1];

            contour_one_cell(p00, p10, p11, p01, level, list, i, j);
        }
    }
}

/*==============================
  gnuplot の set table 的に .dat 出力
==============================*/
void write_segments_as_dat(const char *filename, SegmentList *list)
{
    FILE *fp;
    int n;

    fp = fopen(filename, "w");
    if (fp == NULL) {
        fprintf(stderr, "cannot open %s for writing\n", filename);
        exit(EXIT_FAILURE);
    }

    for (n = 0; n < list->nseg; n++) {
        fprintf(fp, "%.15e %.15e\n", list->seg[n].x1, list->seg[n].y1);
        fprintf(fp, "%.15e %.15e\n", list->seg[n].x2, list->seg[n].y2);
        fprintf(fp, "\n");
    }

    fclose(fp);
}



/*==============================
  main
==============================*/
int main(int argc, char *argv[])
{
    int nn;
    double level = 0.0;
	char ifile[512];
    char dat_name[512];

    double **x, **y, **z;
    int nx, ny;
    SegmentList list;

    const char *base_dir =
        "../../../09_particle_surface_force/arithmetic/20260402_modi_angle/results/csv/"
        "Zhang2_bicg_mu8.79e-01Nx192Ny64dT1.00e-03";


	for (nn=0; nn<101; nn++){
		system("mkdir -p ../../../cont_dat");
        snprintf(ifile, sizeof(ifile), "%s/test2d_005s_%06d.csv", base_dir, nn);
        snprintf(dat_name, sizeof(dat_name), "../../../cont_dat/cont_c_%d.dat",nn);

		read_grid_file(ifile, &x, &y, &z, &nx, &ny);

		printf("read file: %s\n", ifile);
		printf("nx = %d, ny = %d\n", nx, ny);
		printf("output = %s\n", dat_name);

		init_segment_list(&list, nx * ny);
		extract_contour(nx, ny, x, y, z, level, &list);
		write_segments_as_dat(dat_name, &list);

		printf("number of segments = %d\n", list.nseg);

		free_segment_list(&list);
		free_2d_double(x);
		free_2d_double(y);
		free_2d_double(z);
	}

    return 0;
}