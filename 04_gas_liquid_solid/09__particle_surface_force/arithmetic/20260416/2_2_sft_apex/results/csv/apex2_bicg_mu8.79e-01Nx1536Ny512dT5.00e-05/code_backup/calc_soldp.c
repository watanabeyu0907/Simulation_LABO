extern void mkpoi(pois_fnc *, double ***, double ***, double ***, double **, double **, double **, double **);
extern void calc_dp_mgsor(int , pois_fnc *, double ***, double ***, double ***, int , int , int , double , double , int *);
extern void calc_dp_mgcg(int , pois_fnc *, bicg_fnc *, double ***, double ***, double ***, int , int , int , double , double , int *);
extern void calc_dp_mgbicg(int , pois_fnc *, bicg_fnc *, double ***, double ***, double ***, int , int , int , double , double , int *);
extern void bicg_00(pois_fnc *, double **, double **, double **, double **);
extern double calc_div_rms(double **);
extern void calc_soldp_sor(pois_fnc *, double **, double **, int, int *);
extern void calc_soldp_bicg(pois_fnc *, bicg_fnc *,	double **, double **, double, int, int *);
extern void calc_dp_adj(double **, double **, double **);




void calc_sol_dp(double ***dpp,  double ***div, double ***res, double ***phig2, double ***phig3, pois_fnc *pois, bicg_fnc *bicg, double **phir, double **phim, double **phit2, double **phit3)
{
	int mm;
	
	
	mkpoi(pois, res, phig2, phig3, phir, phim, phit2, phit3);
	
	
	// /* -------------------- 4-color MG-SOR --------------------*/
	// calc_dp_mgsor(para.level, pois, dpp, div, res, 1, 10000, 1, 1.0, para.Ep, &mm);
	// printf("mmdp1 = %d\n", mm);
	// /* -------------------- 4-color MG-SOR --------------------*/
	
	
	// /* -------------------- 4-color MG-CG --------------------*/
	// calc_dp_mgcg(para.level, pois, bicg, dpp, div, res, 50, 1, 1, 1.0, para.Ep, &mm);
	// printf("mmdp2 = %d\n", mm);
	// /* -------------------- 4-color MG-BICG --------------------*/
	
	
	/* -------------------- 4-color MG-BICG --------------------*/
	// calc_dp_mgbicg(para.level, pois, bicg, dpp, div, res, 50, 1, 1, 1.0, para.Ep, &mm);
	// printf("mmdp2 = %d\n", mm);
	/* -------------------- 4-color MG-BICG --------------------*/
	
	
	// /* ----------------------- BiCG ----------------------- */
	int jj;
	double err[4];
	bicg_00(&pois[0], phir, phim, phit2, phit3);
	err[0] = calc_div_rms(div[0]);
	calc_soldp_sor(&pois[0], dpp[0], div[0], 50, &mm);
	printf("mmdp1 = %d\n", mm);
	
	calc_soldp_bicg(&pois[0], bicg, dpp[0], div[0], err[0], 5000, &mm);
	printf("mmdp2 = %d\n", mm);
	
	if(mm>1e9)			jj = 200000;
	else if(mm>=1000000)	jj = 100000;
	else				jj = 50000;
	
	calc_soldp_sor(&pois[0], dpp[0], div[0], jj, &mm);
	printf("mmdp3 = %d\n", mm);
	// /* ----------------------- BiCG ----------------------- */
	
	
	// /* -------------------- 4-color SOR --------------------*/
	// calc_soldp_sor(&pois[0], dpp[0], div[0], 100000, &mm);
	// printf("mmdp3 = %d\n", mm);
	// /* -------------------- 4-color SOR --------------------*/
	
	
	calc_dp_adj(dpp[0], phir, phim);
	
}




// // extern void calc_soldp_sor(pois_fnc *, double **, double **, int, int *);
// // extern void calc_dp_adj(double **, double **, double **);
// // extern double calc_div_rms(double **);

// // extern void calc_soldp_bicg(pois_fnc *, bicg_fnc *,	double **, double **, double, int, int *);
// // extern void bicg_00(pois_fnc *, double **, double **, double **, double **);

// // void calc_sol_dp(double **div, double **dpp, pois_fnc *pois, bicg_fnc *bicg, double **phir, double **phim, double **phit2, double **phit3)
// // {
	// // int ii, jj;
	
	// // double err[4];
	
	
	// // bicg_00(pois, phir, phim, phit2, phit3);
	
	// // err[0] = calc_div_rms(div);
	
	
	// // /* -------------------- 4-color SOR --------------------*/
	// // calc_soldp_sor(pois, dpp, div, 50, &ii);
	// // printf("iidp1 = %d\n", ii);
	// // /* -------------------- 4-color SOR --------------------*/
	

	// // /* ----------------------- BiCG ----------------------- */
	// // calc_soldp_bicg(pois, bicg, dpp, div, err[0], 500, &ii);
	// // printf("iidp2 = %d\n", ii);
	// // /* ----------------------- BiCG ----------------------- */
	
	
	// // /* -------------------- 4-color SOR --------------------*/
	// // if(ii>1e9)			jj = 2000;
	// // else if(ii>=1000)	jj = 1000;
	// // else				jj = 500;

	// // calc_soldp_sor(pois, dpp, div, jj, &ii);
	// // printf("iidp3 = %d\n", ii);
	// // /* -------------------- 4-color SOR --------------------*/
	
	// // calc_dp_adj(dpp, phir, phim);
	
// // }
