extern void calc_soldp_sor(double **, double **, int, double *);
extern void boundary_pp(double **);
extern void initial_pp(double **);
extern void calc_dp_adj(double **);
extern double calc_div_rms(double **);

extern void boundary_bicg(bicg_fnc **);
extern void bicg_00(pois_fnc **);
extern void bicg_01(pois_fnc **, double **, double **, double *);
extern void bicg_02(double **, double **, double, double);
extern void bicg_03(pois_fnc **, bicg_fnc **, double **, double **, double *);
extern void bicg_04(pois_fnc **, bicg_fnc **, double *);
extern void bicg_05(bicg_fnc **, double);
extern void bicg_06(pois_fnc **, bicg_fnc **, double *);
extern void bicg_07(bicg_fnc **, double **, double, double, double *);
extern void bicg_08(pois_fnc **, double **, double **, double *);
extern void bicg_09(bicg_fnc **, double, double);

void calc_sol_dp(double **div,   double **dpp,
				pois_fnc **pois, bicg_fnc **bicg)
{
	int ii, jj;
	double sum;
	double err0, err1, err2, err3;
	
	double sma[6];
	double det, cf1, cf2;
	double c1, c2, c3;
	double alpha, beta;
	double d1, d2;
	
		
	
	/* -------------------- 4-color SOR --------------------*/

	ii=0;
	sum=1.0;
	while (sum>para.Ep && ii < 50){
		sum=0.0;				
		
		// 4-color SOR
		for(jj=0; jj<4; jj++){
			calc_soldp_sor(dpp, div, jj, &sum);
			boundary_pp   (dpp);
		}
		
		sum=sqrt(sum/(double)(para.nx*para.ny));
		
		if(ii==0) sum=1.0;
		ii++;
	}
	// printf("iidp1 = %d\n", ii);

	/* -------------------- 4-color SOR --------------------*/
	

	/* ----------------------- BiCG ----------------------- */
	
	err0 = calc_div_rms(div);
	
	bicg_00(pois);	
	bicg_01(pois, dpp, div, sma);
	
	det =   sma[0]*sma[1]-sma[3]*sma[3];
	cf1 = (+sma[1]*sma[4]-sma[3]*sma[5])*det/(det*det+1.0e-99);
	cf2 = (-sma[3]*sma[4]+sma[0]*sma[5])*det/(det*det+1.0e-99);
	
	bicg_02(dpp, div, cf1, cf2);	
	bicg_03(pois, bicg, dpp, div, &sum);
	
	c1 = sum;
	
	boundary_bicg(bicg);
	
	ii = 0;
	jj = 0;
	sum = 1.0;
	while (sum>para.Ep && ii < 250){
		
		bicg_04(pois, bicg, &sum);
		c2 = sum;
		alpha = c1*c2/(c2*c2+1.0e-99);
		
		bicg_05(bicg, alpha);
		boundary_bicg(bicg);
		
		bicg_06(pois, bicg, sma);		
		
		d1 = sma[0];
		d2 = sma[1];
		c3 = d1*d2/(d2*d2+1.0e-99);
		
		bicg_07(bicg, dpp, alpha, c3, &sum);
		
		c1 = sum;
		beta = c1*(c2*c3)/((c2*c3)*(c2*c3)+1.0e-99);
		
		boundary_pp(dpp);
		boundary_bicg(bicg);
		
		bicg_08(pois, dpp, div, &sum);
		
		err1 = sum;
		sum  = err1/err0;
		
		if(ii==0) err2 = err1 + 1.0e-99;
		if(ii>=1 && err1>=err3)	jj++;
		if(jj>=0 && err1/err2>1000){
			
			initial_pp (dpp);
			boundary_pp(dpp);
			ii = 1e9;
		}
		else{
			
			err3 = err1;
			bicg_09(bicg, beta, c3);
			boundary_bicg(bicg);
			
		}
		
		if(ii<10) sum=1.0;
		ii++;
	}
	// printf("iidp2 = %d\n", ii);
	
	// /* ----------------------- BiCG ----------------------- */
	
	
	/* -------------------- 4-color SOR --------------------*/

	if(ii>1e5){
		
		ii=0;
		sum=1.0;
		while (sum>para.Ep && ii < 300){
			sum=0.0;				
			
			// 4-color SOR
			for(jj=0; jj<4; jj++){
				calc_soldp_sor(dpp, div, jj, &sum);
				boundary_pp   (dpp);
			}
			
			sum=sqrt(sum/(double)(para.nx*para.ny));
			
			if(ii==0) sum=1.0;
			ii++;
		}
		// printf("iidp3 = %d\n", ii);
		
	}

	/* -------------------- 4-color SOR --------------------*/
	
	calc_dp_adj(dpp);
	
}