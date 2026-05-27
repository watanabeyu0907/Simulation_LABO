#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_LINE 1024
#define MAX_DATA 10000      // 最大行数
#define TARGET_COL 20       // y値として使う列（23列目 = インデックス22）
#define EPS 1e-8            // 浮動小数の比較許容誤差

#define BSD "Bubble_Rise_Arithmetic_c_bdi_cls_vof_dim/results/csv/"
#define AFD "/test2d_004s_stat.csv"

// データ構造
typedef struct {
    double x;
    double y;
} Data;

// CSVからデータ読み込み
int load_csv(const char* path, Data* data_arr, int max_count) {
    FILE* fp = fopen(path, "r");
    if (!fp) return -1;

    char line[MAX_LINE];
    int count = 0;
    while (fgets(line, MAX_LINE, fp) && count < max_count) {
        char* token = strtok(line, ",");
        if (!token) continue;
        double x = atof(token);

        for (int i = 1; i <= TARGET_COL; i++) {
            token = strtok(NULL, ",");
            if (!token) break;
        }
        double y = token ? atof(token) : 0.0;

        data_arr[count].x = x;
        data_arr[count].y = y;
        count++;
    }

    fclose(fp);
    return count;
}

// x値に一致するインデックスを探す（誤差許容）
int find_y_for_x(Data* data_arr, int n, double x) {
    for (int i = 0; i < n; i++) {
        if (fabs(data_arr[i].x - x) < EPS) {
            return i;
        }
    }
    return -1;
}

int main(void) {
    char path1[256], path2[256], path3[256], path4[256],pathout[256];
    sprintf(path1, "%s%s%s", BSD, "Case1Nx60Ny120dT0.0010", AFD);
    sprintf(path2, "%s%s%s", BSD, "Case1Nx120Ny240dT0.0005", AFD);
    sprintf(path3, "%s%s%s", BSD, "Case1Nx240Ny480dT0.0002", AFD);
    sprintf(path4, "%s%s", BSD, "Case1Nx480Ny960dT0.0002/test2d_003s_stat.csv");
	
	sprintf(pathout, "%s%s", BSD, "diff_Case1_mass_center.csv");


    Data data1[MAX_DATA], data2[MAX_DATA], data3[MAX_DATA], data4[MAX_DATA];
    int n1 = load_csv(path1, data1, MAX_DATA);
    int n2 = load_csv(path2, data2, MAX_DATA);
    int n3 = load_csv(path3, data3, MAX_DATA);
    int n4 = load_csv(path4, data4, MAX_DATA);

    if (n1 <= 0 || n2 <= 0 || n3 <= 0 || n4 <= 0) {
        fprintf(stderr, "読み込みに失敗しました。\n");
        return 1;
    }

    FILE* fout = fopen(pathout, "w");
    if (!fout) {
        fprintf(stderr, "出力ファイルが開けません。\n");
        return 1;
    }

    // ヘッダー行
    fprintf(fout, "x,y1(Nx60),y2(Nx120),y3(Nx240),y4(Nx480), y1-y4,y2-y4,y3-y4\n");
    fprintf(fout, "%f, %f,%f,%f,%f, %f,%f,%f \n", 0.0, 0.0,0.0,0.0,0.0,0.0,0.0,0.0);

    // 粗いデータ（file01）を基準に
    for (int i = 0; i < n1; i++) {
        double x = data1[i].x;
        int i2 = find_y_for_x(data2, n2, x);
        int i3 = find_y_for_x(data3, n3, x);
        int i4 = find_y_for_x(data4, n4, x);
        if (i2 >= 0 && i3 >= 0 && i4 > 0) {
			
			double y1 = data1[i].y;
            double y2 = data2[i2].y;
            double y3 = data3[i3].y;
			double y4 = data4[i4].y;

            fprintf(fout, "%f, %f,%f,%f,%f, %f,%f,%f \n", x, y1,y2,y3,y4, y1-y4,y2-y4, y3-y4);

        }
    }

    fclose(fout);
    printf("出力完了: %s\n",pathout);
    return 0;
}



// // // #include <stdio.h>
// // // #include <stdlib.h>
// // // #include <string.h>
// // // #include <math.h>

// // // #define MAX_LINE 1024
// // // #define MAX_DATA 10000      // 最大行数
// // // #define TARGET_COL 22       // y値として使う列（23列目 = インデックス22）
// // // #define EPS 1e-8            // 浮動小数の比較許容誤差

// // // #define BSD "Bubble_Rise_Harmonic_c_bdi_cls_vof_dim/results/csv/"
// // // #define AFD "/test2d_004s_stat.csv"

// // // // データ構造
// // // typedef struct {
    // // // double x;
    // // // double y;
// // // } Data;

// // // // CSVからデータ読み込み
// // // int load_csv(const char* path, Data* data_arr, int max_count) {
    // // // FILE* fp = fopen(path, "r");
    // // // if (!fp) return -1;

    // // // char line[MAX_LINE];
    // // // int count = 0;
    // // // while (fgets(line, MAX_LINE, fp) && count < max_count) {
        // // // char* token = strtok(line, ",");
        // // // if (!token) continue;
        // // // double x = atof(token);

        // // // for (int i = 1; i <= TARGET_COL; i++) {
            // // // token = strtok(NULL, ",");
            // // // if (!token) break;
        // // // }
        // // // double y = token ? atof(token) : 0.0;

        // // // data_arr[count].x = x;
        // // // data_arr[count].y = y;
        // // // count++;
    // // // }

    // // // fclose(fp);
    // // // return count;
// // // }

// // // // x値に一致するインデックスを探す（誤差許容）
// // // int find_y_for_x(Data* data_arr, int n, double x) {
    // // // for (int i = 0; i < n; i++) {
        // // // if (fabs(data_arr[i].x - x) < EPS) {
            // // // return i;
        // // // }
    // // // }
    // // // return -1;
// // // }

// // // int main(void) {
    // // // char path1[256], path2[256], path3[256], pathout[256];
    // // // sprintf(path1, "%s%s%s", BSD, "Case1Nx60Ny120dT0.0010", AFD);
    // // // sprintf(path2, "%s%s%s", BSD, "Case1Nx120Ny240dT0.0005", AFD);
    // // // sprintf(path3, "%s%s%s", BSD, "Case1Nx240Ny480dT0.0002", AFD);

    // // // sprintf(pathout, "%sdiff_Case2.csv", BSD);

    // // // Data data1[MAX_DATA], data2[MAX_DATA], data3[MAX_DATA];
    // // // int n1 = load_csv(path1, data1, MAX_DATA);
    // // // int n2 = load_csv(path2, data2, MAX_DATA);
    // // // int n3 = load_csv(path3, data3, MAX_DATA);

    // // // if (n1 <= 0 || n2 <= 0 || n3 <= 0) {
        // // // fprintf(stderr, "読み込みに失敗しました。\n");
        // // // return 1;
    // // // }

    // // // FILE* fout = fopen(pathout, "w");
    // // // if (!fout) {
        // // // fprintf(stderr, "出力ファイルが開けません。\n");
        // // // return 1;
    // // // }

    // // // // ヘッダー行
    // // // fprintf(fout, "x,y1(Nx60),y2(Nx120),y3(Nx240),y2-y3,y1-y3\n");

    // // // for (int i = 0; i < n1; i++) {
        // // // double x = data1[i].x;
        // // // int i2 = find_y_for_x(data2, n2, x);
        // // // int i3 = find_y_for_x(data3, n3, x);

        // // // if (i2 >= 0 && i3 >= 0) {
            // // // double y1 = data1[i].y;
            // // // double y2 = data2[i2].y;
            // // // double y3 = data3[i3].y;

            // // // fprintf(fout, "%f,%f,%f,%f,%f,%f\n",
                    // // // x, y1, y2, y3, y1 - y3, y2 - y3);
        // // // }
    // // // }

    // // // fclose(fout);
    // // // printf("出力完了: %s\n", pathout);
    // // // return 0;
// // // }
