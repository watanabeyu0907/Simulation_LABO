#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MAX_LINE 1024
#define MAX_DATA 10000
#define BSD "Bubble_Rise_Arithmetic_c_bdi_cls_vof_dim/results/csv/"
#define ASD "diff_Case1_mass_center"

double L2_norm(double *diff, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; i++)
        sum += diff[i] * diff[i];
    return sqrt(sum);
}

double Linf_norm(double *diff, int n) {
    double max = 0.0;
    for (int i = 0; i < n; i++) {
        double abs_val = fabs(diff[i]);
        if (abs_val > max)
            max = abs_val;
    }
    return max;
}

int main() {
    char pathin[256], pathout[256];
    double x[MAX_DATA],y1[MAX_DATA], y2[MAX_DATA], y3[MAX_DATA], y4[MAX_DATA];
    double d14[MAX_DATA], d24[MAX_DATA], d34[MAX_DATA];
    int n = 0;
    char line[MAX_LINE];
	
	sprintf(pathin, "%s%s%s", BSD, ASD,".csv");
	sprintf(pathout, "%s%s%s", BSD, ASD,"_L2_Linf.csv");

    FILE *fp = fopen(pathin, "r");
    if (!fp) {
        perror("入力ファイルを開けませんでした");
        return 1;
    }
    FILE* fout = fopen(pathout, "w");
    if (!fout) {
        fprintf(stderr, "出力ファイルが開けません。\n");
        return 1;
    }


    while (fgets(line, sizeof(line), fp) && n < MAX_DATA) {
        if (sscanf(line, "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &x[n],&y1[n], &y2[n], &y3[n], &y4[n],&d14[n],&d24[n],&d34[n]) == 8) {
            n++;
        }
    }
    // ヘッダー行
    fprintf(fout, "grid number-Nx480, L2,Linf\n");
    fprintf(fout, "60, %f,%f \n", L2_norm(d14, n), Linf_norm(d14, n));
    fprintf(fout, "120, %f,%f \n", L2_norm(d24, n), Linf_norm(d24, n));
    fprintf(fout, "240, %f,%f \n", L2_norm(d34, n), Linf_norm(d34, n));

	


    fclose(fp);
    fclose(fout);
    printf("y1 - y4: L2 = %e, Linf = %e\n", L2_norm(d14, n), Linf_norm(d14, n));
    printf("y2 - y4: L2 = %e, Linf = %e\n", L2_norm(d24, n), Linf_norm(d24, n));
    printf("y3 - y4: L2 = %e, Linf = %e\n", L2_norm(d34, n), Linf_norm(d34, n));

    return 0;
}











