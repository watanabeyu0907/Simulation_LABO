# include "watasys.h"
# include "watafnc.h"

void calc_sol_dp(double ***dpp, double ***div, double ***res, pois_fnc *pois, bicg_fnc *bicg, double **phir, double **phim)
{
	int mm;
	
	
	mkpoi(pois, res, phir, phim);
	
	
	// /* -------------------- 4-color MG-SOR --------------------*/
	// calc_dp_mgsor(para.level, pois, dpp, div, res, 1, 1000, 1, 1.0, para.Ep, &mm);
	// // printf("mmdp1 = %d\n", mm);
	// /* -------------------- 4-color MG-SOR --------------------*/
	
	
	// /* -------------------- 4-color MG-CG --------------------*/
	// calc_dp_mgcg(para.level, pois, bicg, dpp, div, res, 50, 1, 1, 1.0, para.Ep, &mm);
	// // printf("mmdp2 = %d\n", mm);
	// /* -------------------- 4-color MG-BICG --------------------*/
	
	
	/* -------------------- 4-color MG-BICG --------------------*/
	calc_dp_mgbicg(para.level, pois, bicg, dpp, div, res, 50, 1, 1, 1.0, para.Ep, &mm);
	// printf("mmdp2 = %d\n", mm);
	/* -------------------- 4-color MG-BICG --------------------*/
	
	
	// /* ----------------------- BiCG ----------------------- */
	// int jj;
	// double err[4];
	// bicg_00(&pois[0], phir, phim);
	// err[0] = calc_div_rms(div[0]);
	// calc_soldp_sor(&pois[0], dpp[0], div[0], 50, &mm);
	// // printf("mmdp1 = %d\n", mm);
	
	// calc_soldp_bicg(&pois[0], bicg, dpp[0], div[0], err[0], 500, &mm);
	// // printf("mmdp2 = %d\n", mm);
	
	// if(mm>1e9)			jj = 2000;
	// else if(mm>=1000)	jj = 1000;
	// else				jj = 500;
	
	// calc_soldp_sor(&pois[0], dpp[0], div[0], jj, &mm);
	// // printf("mmdp3 = %d\n", mm);
	// /* ----------------------- BiCG ----------------------- */
	
	
	// /* -------------------- 4-color SOR --------------------*/
	// calc_soldp_sor(&pois[0], dpp[0], div[0], 10000, &mm);
	// // printf("mmdp3 = %d\n", mm);
	// /* -------------------- 4-color SOR --------------------*/
	
	
	calc_dp_adj(dpp[0], phir, phim);
	
}
