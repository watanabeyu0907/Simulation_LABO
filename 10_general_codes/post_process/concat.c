#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
# include "watasys.h"
typedef struct {
    int ex, ey;   /* 確保した配列サイズ（列=ex, 行=ey） */
    double **posx;
    double **posy;

    double **velx;
    double **vely;

    double **pres;
    double **divu;
    double **rot;
    double **phir;
    double **phim;
    double **phif;
    double **phit;
    double **lvm;
    double **dlt;
    double **extx;
    double **exty;
    double **dive;
    double **sftx;
    double **sfty;
    double **sfd;
    double **lvf;
    double **vv_x;
    double **vv_y;
} post_arrays;



extern void alloc_post_arrays(post_arrays *A, int ey, int ex);
extern void free_post_arrays(post_arrays *A);
extern void read_core(const char *input_path, post_arrays *P, int nx, int ny);
extern void write_core(const char *output_path, const post_arrays *P, int nx, int ny);




// 全体の流れ　関数、変数設定
// array2D,free2Dを設定、
// read_coreにて、velx,vely,presを2Dデータに保有
// write_coreを作成し直して、書き出し。



int main(void) {
	post_arrays post;

	int nx = 64;
	int ny = 64;
	int ex,ey;
	ex = nx+4;
	ey = ny+4;
	char input_path[] ="test_csv/test2d_003s_000001.csv";
	char output_path[]="test_csv/test2d_003s_modified.csv";


	/* 例：必要な配列を確保 */
	alloc_post_arrays(&post, ey, ex);

	read_core(input_path, &post, nx, ny);
	write_core(output_path, &post, nx, ny);

	free_post_arrays(&post);
	

    return 0;

}

void alloc_post_arrays(post_arrays *A, int ey, int ex)
{
    A->ey = ey;
    A->ex = ex;

    array2D(A->posx, ey, ex, double);
    array2D(A->posy, ey, ex, double);

    array2D(A->velx, ey, ex, double);
    array2D(A->vely, ey, ex, double);

    array2D(A->pres, ey, ex, double);
    array2D(A->divu, ey, ex, double);
    array2D(A->rot,  ey, ex, double);

    array2D(A->phir, ey, ex, double);
    array2D(A->phim, ey, ex, double);
    array2D(A->phif, ey, ex, double);
    array2D(A->phit, ey, ex, double);

    array2D(A->lvm,  ey, ex, double);
    array2D(A->dlt,  ey, ex, double);

    array2D(A->extx, ey, ex, double);
    array2D(A->exty, ey, ex, double);
    array2D(A->dive, ey, ex, double);

    array2D(A->sftx, ey, ex, double);
    array2D(A->sfty, ey, ex, double);

    array2D(A->sfd,  ey, ex, double);
    array2D(A->lvf,  ey, ex, double);

    array2D(A->vv_x, ey, ex, double);
    array2D(A->vv_y, ey, ex, double);
}
void free_post_arrays(post_arrays *A)
{
    int ey = A->ey;
    int ex = A->ex;

    free2D(A->posx, ey, ex);
    free2D(A->posy, ey, ex);

    free2D(A->velx, ey, ex);
    free2D(A->vely, ey, ex);

    free2D(A->pres, ey, ex);
    free2D(A->divu, ey, ex);
    free2D(A->rot,  ey, ex);

    free2D(A->phir, ey, ex);
    free2D(A->phim, ey, ex);
    free2D(A->phif, ey, ex);
    free2D(A->phit, ey, ex);

    free2D(A->lvm,  ey, ex);
    free2D(A->dlt,  ey, ex);

    free2D(A->extx, ey, ex);
    free2D(A->exty, ey, ex);
    free2D(A->dive, ey, ex);

    free2D(A->sftx, ey, ex);
    free2D(A->sfty, ey, ex);

    free2D(A->sfd,  ey, ex);
    free2D(A->lvf,  ey, ex);

    free2D(A->vv_x, ey, ex);
    free2D(A->vv_y, ey, ex);

    /* 二重free防止のためNULL化（保険） */
    A->posx = A->posy = NULL;
    A->velx = A->vely = NULL;
    A->pres = A->divu = A->rot = NULL;
    A->phir = A->phim = A->phif = A->phit = NULL;
    A->lvm  = A->dlt  = NULL;
    A->extx = A->exty = A->dive = NULL;
    A->sftx = A->sfty = NULL;
    A->sfd  = A->lvf  = NULL;
    A->vv_x = A->vv_y = NULL;

    A->ex = A->ey = 0;
}



void read_core(const char *input_path, post_arrays *P, int nx, int ny)
{
    FILE *fp;
    char line[4096];
    int ii = 0, jj = 0;

    /* 24列分 */
    double c1, c2, c3;
    double c4, c5, c6;
    double c7, c8, c9;
    double c10, c11, c12, c13;
    double c14, c15;
    double c16, c17, c18;
    double c19, c20;
    double c21, c22;
    double c23, c24;

    /* 配列サイズチェック */
    if (P->ex < nx + 3 || P->ey < ny + 3) {
        printf("ERROR: read_core array size too small: ex=%d ey=%d, need ex>=%d ey>=%d\n",
               P->ex, P->ey, nx + 3, ny + 3);
        exit(1);
    }

    fp = fopen(input_path, "r");
    if (!fp) {
        printf("ERROR: cannot open %s\n", input_path);
        exit(1);
    }

    /* ヘッダ3行を読み飛ばし（write_core互換） */
    fgets(line, sizeof(line), fp);
    fgets(line, sizeof(line), fp);
    fgets(line, sizeof(line), fp);

    ii = 0;
    jj = 0;

    while (fgets(line, sizeof(line), fp) != NULL) {

        /* 空行スキップ */
        if (strlen(line) < 5) continue;

        int nread = sscanf(line,
            "%lf, %lf, %lf, "
            "%lf, %lf, %lf, "
            "%lf, %lf, %lf, "
            "%lf, %lf, %lf, %lf, "
            "%lf, %lf, "
            "%lf, %lf, %lf, "
            "%lf, %lf, "
            "%lf, %lf, "
            "%lf, %lf",
            &c1, &c2, &c3,
            &c4, &c5, &c6,
            &c7, &c8, &c9,
            &c10, &c11, &c12, &c13,
            &c14, &c15,
            &c16, &c17, &c18,
            &c19, &c20,
            &c21, &c22,
            &c23, &c24
        );

        if (nread < 24) {
            printf("WARN: parse failed at jj=%d ii=%d\n", jj, ii);
            continue;
        }

        /* 念のため境界チェック */
        if (jj < 0 || jj >= P->ey || ii < 0 || ii >= P->ex) {
            printf("ERROR: index out of range jj=%d ii=%d (ey=%d ex=%d)\n",
                   jj, ii, P->ey, P->ex);
            fclose(fp);
            exit(1);
        }

        /* 列番号に対応して代入（3列目と6列目は常に0だが読み捨て） */
        P->posx[jj][ii] = c1;   /*  1 */
        P->posy[jj][ii] = c2;   /*  2 */

        P->velx[jj][ii] = c4;   /*  4 */
        P->vely[jj][ii] = c5;   /*  5 */

        P->pres[jj][ii] = c7;   /*  7 */
        P->divu[jj][ii] = c8;   /*  8 */
        P->rot [jj][ii] = c9;   /*  9 */
        P->phir[jj][ii] = c10;  /* 10 */
        P->phim[jj][ii] = c11;  /* 11 */
        P->phif[jj][ii] = c12;  /* 12 */
        P->phit[jj][ii] = c13;  /* 13 */
        P->lvm [jj][ii] = c14;  /* 14 */
        P->dlt [jj][ii] = c15;  /* 15 */
        P->extx[jj][ii] = c16;  /* 16 */
        P->exty[jj][ii] = c17;  /* 17 */
        P->dive[jj][ii] = c18;  /* 18 */
        P->sftx[jj][ii] = c19;  /* 19 */
        P->sfty[jj][ii] = c20;  /* 20 */
        P->sfd [jj][ii] = c21;  /* 21 */
        P->lvf [jj][ii] = c22;  /* 22 */
        P->vv_x[jj][ii] = c23;  /* 23 */
        P->vv_y[jj][ii] = c24;  /* 24 */

        /* 次の格子へ（write_coreと同順） */
        ii++;
        if (ii >= nx + 3) {
            ii = 0;
            jj++;
            if (jj >= ny + 3) break;
        }
    }

    fclose(fp);
}


void write_core(const char *output_path, const post_arrays *P, int nx, int ny)
{
    FILE *fp;
    int ii, jj;

    /* 配列サイズチェック */
    if (P->ex < nx + 3 || P->ey < ny + 3) {
        printf("ERROR: write_core array size too small: ex=%d ey=%d, need ex>=%d ey>=%d\n",
               P->ex, P->ey, nx + 3, ny + 3);
        exit(1);
    }

    fp = fopen(output_path, "w");
    if (fp == NULL) {
        printf("ERROR: cannot open %s\n", output_path);
        exit(1);
    }
    printf("  writing: %s\n", output_path);

    /* ヘッダ（元write_core互換） */
    fprintf(fp, "#Postprocess, 5\n");
    fprintf(fp, "#,%d, %d\n", nx, ny);
    fprintf(fp, "#        xx[m],          yy[m], zz[m],");
    fprintf(fp, "        uu[m/s],        vv[m/s], ww[m/s],");
    fprintf(fp, "      pp[m/s^2],      divu[1/s],       omg[1/s],");
    fprintf(fp, "        phir[-],        phim[-],        phif[-],        phit[-],");
    fprintf(fp, "         lvm[-],         dlt[-],");
    fprintf(fp, "        eu[m/s],        ev[m/s],      dive[m/s],");
    fprintf(fp, "      sx[m/s^2],      sy[m/s^2],");
    // fprintf(fp, "         sfd[-],         lvf[-],");
    // fprintf(fp, "     vvv_x[m/s],     vvv_y[m/s],");
    fprintf(fp, "\n");

    for (jj = 0; jj < ny + 3; jj++) {
        for (ii = 0; ii < nx + 3; ii++) {

            fprintf(fp, "% 8.7le, ", P->posx[jj][ii]);  /*  1 */
            fprintf(fp, "% 8.7le, ", P->posy[jj][ii]);  /*  2 */
            fprintf(fp, "    0, ");                      /*  3 */
            fprintf(fp, "% 8.7le, ", P->velx[jj][ii]);  /*  4 */
            fprintf(fp, "% 8.7le, ", P->vely[jj][ii]);  /*  5 */
            fprintf(fp, "      0, ");                    /*  6 */
            fprintf(fp, "% 8.7le, ", P->pres[jj][ii]);  /*  7 */
            fprintf(fp, "% 8.7le, ", P->divu[jj][ii]);  /*  8 */
            fprintf(fp, "% 8.7le, ", P->rot [jj][ii]);  /*  9 */
            fprintf(fp, "% 8.7le, ", P->phir[jj][ii]);  /* 10 */
            fprintf(fp, "% 8.7le, ", P->phim[jj][ii]);  /* 11 */
            fprintf(fp, "% 8.7le, ", P->phif[jj][ii]);  /* 12 */
            fprintf(fp, "% 8.7le, ", P->phit[jj][ii]);  /* 13 */
            fprintf(fp, "% 8.7le, ", P->lvm [jj][ii]);  /* 14 */
            fprintf(fp, "% 8.7le, ", P->dlt [jj][ii]);  /* 15 */
            fprintf(fp, "% 8.7le, ", P->extx[jj][ii]);  /* 16 */
            fprintf(fp, "% 8.7le, ", P->exty[jj][ii]);  /* 17 */
            fprintf(fp, "% 8.7le, ", P->dive[jj][ii]);  /* 18 */
            fprintf(fp, "% 8.7le, ", P->sftx[jj][ii]);  /* 19 */
            fprintf(fp, "% 8.7le, ", P->sfty[jj][ii]);  /* 20 */
            // fprintf(fp, "% 8.7le, ", P->sfd [jj][ii]);  /* 21 */
            // fprintf(fp, "% 8.7le, ", P->lvf [jj][ii]);  /* 22 */
            // fprintf(fp, "% 8.7le, ", P->vv_x[jj][ii]);  /* 23 */
            // fprintf(fp, "% 8.7le, ", P->vv_y[jj][ii]);  /* 24 */
            fprintf(fp, "\n");
        }
        fprintf(fp, "\n");
    }

    fclose(fp);
}
