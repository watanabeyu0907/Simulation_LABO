#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h> 

#define MAX_LINE 1024
#define MAX_DATA 10000
#define BSD "Bubble_Rise_Arithmetic_c_bdi_cls_vof_dim/results/csv/"
#define ASD "diff_Case1_mass_center"


int main(void) {
    char filename_in[512],filename_out_csv[512], filename_out_dat[512];
    char filename_dir[512];
	char filename_cond[512];
	char filename_out_af[512];
    FILE *fp_in, *fp1_out, *fp2_out ;
    char buffer[2048];
	
    int i, j;
    strcpy(filename_dir,    "../03_solid_liquid/80_IBM_wata_md/add/results/csv");
    strcpy(filename_cond,   "Gl2_ro125Nx128Ny384dT1.00e-04");
    strcpy(filename_out_af, "merged_dph");
	
    // 出力ファイルを作成
    sprintf(filename_out_csv, "%s/%s/%s.csv", filename_dir, filename_cond, filename_out_af);	
    sprintf(filename_out_dat, "%s/%s/%s.dat", filename_dir, filename_cond, filename_out_af);	
	
	
    fp1_out = fopen(filename_out_csv, "w");
    if (fp1_out == NULL) {
        perror("output file open error");
        return 1;
    }
    fp2_out = fopen(filename_out_dat, "w");	
    if (fp2_out == NULL) {
        perror("output file open error");
        return 1;
    }
    fprintf(fp1_out, "#tt[s] ,xx[m]   ,yy[m]   ,zz[m]   ,uu[m/s] ,vv[m/s] ,ww[m/s] ,theta[rad] ,dia[m]   \n");
	fprintf(fp2_out, "#tt[s] xx[m] yy[m] zz[m] uu[m/s] vv[m/s] ww[m/s] theta[rad] dia[m]\n");

    // 0 から 90 までのファイルを順に処理
    for (i = 0; i <= 300; i++) {
        // 入力ファイル名を生成
        sprintf(filename_in, "%s/%s/test2d_001s_dph_%06d.csv",filename_dir,filename_cond,i);

        fp_in = fopen(filename_in, "r");
        if (fp_in == NULL) {
            perror("input file open error");
            fprintf(stderr, "cannot open: %s\n", filename_in);
            continue;  // 読めないファイルはスキップ
        }

        // 前3行を読み飛ばす
        for (j = 0; j < 3; j++) {
            if (fgets(buffer, sizeof(buffer), fp_in) == NULL) {
                break;
            }
        }

        // 4行目を読み込む
        if (fgets(buffer, sizeof(buffer), fp_in) != NULL) {
            // 1列目～8列目を抽出して出力
            double vals[8];
            if (sscanf(buffer, "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",
                       &vals[0], &vals[1], &vals[2], &vals[3],
                       &vals[4], &vals[5], &vals[6], &vals[7]) == 8) {
                fprintf(fp1_out, "% 8.7le,% 8.7le,% 8.7le,% 8.7le,% 8.7le,% 8.7le,% 8.7le,% 8.7le,% 8.7le\n",
                        0.3/90.0*(double)i,  vals[0], vals[1], vals[2], vals[3],
                        vals[4], vals[5], vals[6], vals[7]);
				fprintf(fp2_out, "%8.7le %8.7le %8.7le %8.7le %8.7le %8.7le %8.7le %8.7le %8.7le\n",
						0.3/90.0*(double)i, vals[0], vals[1], vals[2], vals[3],
						vals[4], vals[5], vals[6], vals[7]);
						
            }
        }

        fclose(fp_in);
    }

    fclose(fp1_out);
    fclose(fp2_out);	
    return 0;
}
