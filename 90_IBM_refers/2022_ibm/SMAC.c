extern void boundary_uu(coord **);
extern void boundary_pp(double **);
extern void initial_uu(coord **);
extern void initial_pp(double **);
extern void initial_aa(double **, coord **);

extern void memmove_coord(coord **, coord **);
extern void calc_div(coord **, double **);
extern void correct_up(coord **, double **, double **);
extern void correct_uv(coord **, coord **);

extern void calc_sol_dp(double **, double **, pois_fnc **, bicg_fnc **);
extern void calc_NSeq(coord **, coord **, coord **, double **, coord **);

extern void initial_fs(coord *, double *);
extern void initial_fm(dem_fnc *);
extern void initial_dia(dem_fnc *);
extern void initial_vv(coord *);
extern void initial_yy(dem_fnc *, coord *);

// extern void ptcl_frc(
	// dem_fnc *, 
	// coord *, coord *, double *, 
	// coord *, double *, 
	// double **, 
	// double **, coord **, 
	// double ***, coord ***, 
	// double ***, coord ***, 
	// coord **, coord **, double **);
	
extern void ptcl_frc_01(dem_fnc *, coord *, double ***, coord ***);
extern void ptcl_frc_02(dem_fnc *, coord *, double **, double ***, coord ***, double ***, coord ***);
extern void ptcl_frc_03(coord *, coord *, double *, double **, coord **, double ***, coord ***, coord **, coord **);
extern void ptcl_frc_04(dem_fnc *, coord *, coord *, double *, coord *, double *, double ***, coord ***, coord **, double **);

extern void ptcl_col(dem_fnc *, dem_cell **, int *, coord *, coord *, coord *, double *, double *, double *, coord *, double *, int);
extern void ptcl_pos(coord *, coord *, coord *, coord *, double *, double *, double *, double *);
extern void ptcl_vel(dem_fnc *,coord *, coord *, coord *, double *, double *, double *, coord *, coord *, coord *, double *, double *, double *, coord *, coord *, coord *, double *, double *, double *, double *);
extern void ptcl_lst(coord *, dem_cell **, int *);

extern void makesmooth(double **);


void SMAC(  char   File[], double **data,
			coord  **uu1, coord  **uu2, coord  **uu3, coord  **adv,
			double **ppp, double **dpp, double **div,
			pois_fnc **pois,
			bicg_fnc **bicg,
			dem_cell **demc,
			dem_fnc *dem,
			coord   *yy1, coord  *yy2, coord  *yy3,
			coord   *vv1, coord  *vv2, coord  *vv3,
			double  *th1, double *th2, double *th3,
			double  *og1, double *og2, double *og3,
			int *nxt, double **smooth,
			double  **aaa, coord  **aax, 
			double ***taa, coord ***tax, 
			double ***saa, coord ***sax, 
			coord   **vx2, coord  **vx3,
			coord    *cf1, coord   *cf2, coord   *cf3,
			double   *cm1, double  *cm2, double  *cm3,
			coord    *ff1, coord   *ff2, coord   *ff3,
			double   *fm1, double  *fm2, double  *fm3)
{	
	int cn;
	char fname[256], sys[256];
	int ii;
	double TT;
	int numd=100;	
	
	time_t time1, time2;
	time_t tNS=0, tPP=0, tFS=0, tUP=0;
	
	
	cn=strrchr(File,'.')-File;
	strncpy(fname, File, cn);
	fname[cn]='\0';

	sprintf(sys,"mkdir %s\n", fname);
	system(sys);
	

	makesmooth(smooth);
	
	initial_uu(uu1);
	initial_uu(uu2);
	initial_uu(uu3);
	initial_uu(vx2);
	initial_uu(vx3);
	initial_pp(ppp);
	initial_aa(aaa, aax);

	initial_dia(dem);

	initial_yy(dem, yy1);
	initial_vv(vv1);
	initial_vv(vv2);
	initial_vv(vv3);
	memcpy(yy2, yy1, (para.np+4)*sizeof(coord));
	memcpy(yy3, yy1, (para.np+4)*sizeof(coord));
	
	ptcl_lst(yy2, demc, nxt);
	ptcl_lst(yy3, demc, nxt);
	ptcl_col(dem, demc, nxt, yy1, yy2, vv2, th1, th2, og2, cf2, cm2, 1);
	ptcl_col(dem, demc, nxt, yy2, yy3, vv3, th2, th3, og3, cf3, cm3, 1);
	ptcl_frc_01(dem, yy2, taa, tax);
	ptcl_frc_01(dem, yy3, taa, tax);
	ptcl_frc_02(dem, yy2, smooth,taa, tax, saa, sax);
	ptcl_frc_02(dem, yy3, smooth,taa, tax, saa, sax);
	ptcl_frc_03(yy2, vv2, og2, aaa, aax, saa, sax, vx3, uu3);
	ptcl_frc_03(yy2, vv3, og3, aaa, aax, saa, sax, vx3, uu3);
	ptcl_frc_04(dem, yy2, vv2, og2, ff2, fm2, saa, sax, uu3, ppp);
	ptcl_frc_04(dem, yy3, vv3, og3, ff3, fm3, saa, sax, uu3, ppp);
	
	write_data(fname,
			0, data, 
			uu2, uu3, 
			ppp, div,
			aaa, aax, vx2, vx3,
			dem,
			yy3, vv3, th3);
	
	puts("");
	puts("  calculating...");
	TT=0.0;
	while (TT<para.cT){
		TT+=para.dT;
		
		printf("TT = %le\n", TT);
		for(ii=0; ii<=TT/para.cT*numd; ii++){
			if(TT/para.cT*numd-ii<para.dT/para.cT*numd){
				printf("  %3.1f sec\t%3.1f%%\n",TT, TT/para.cT*100);
			}
		}
		
		time1=clock();
		// ( 1 ) calculation of N.-S. eq.
		calc_NSeq(uu1, uu2, uu3, ppp, adv);
		time2=clock();
		tNS+=(time2-time1);
		
		time1=clock();
		// ( 2 ) calculation of continuity eq.
		calc_div   (uu3, div);
		calc_sol_dp(div, dpp, pois, bicg);
		correct_up (uu3, ppp, dpp);
		boundary_uu(uu3);
		boundary_pp(ppp);
		time2=clock();
		tPP+=(time2-time1);
		
		time1=clock();
		// ( 3 ) calculation of particle motion
		ptcl_lst(yy2, demc, nxt);
		ptcl_col(dem, demc, nxt, yy1, yy2, vv2, th1, th2, og2, cf2, cm2, 1);
		
		double sum;
		
		ptcl_frc_01(dem, yy2, taa, tax);
		ptcl_frc_02(dem, yy2, smooth,taa, tax, saa, sax);
		ptcl_frc_03(yy2, vv2, og2, aaa, aax, saa, sax, vx3, uu3);
		ptcl_frc_04(dem, yy2, vv2, og2, ff2, fm2, saa, sax, uu3, ppp);
		
		
		ii=0;
		sum=1;
		while (sum>para.Ep && ii < 100){
			sum=0;
			
			ptcl_lst(yy3, demc, nxt);
			ptcl_col(dem, demc, nxt, yy2, yy3, vv3, th2, th3, og3, cf3, cm3, 0);
			
			ptcl_frc_01(dem, yy3, taa, tax);
			ptcl_frc_02(dem, yy3, smooth,taa, tax, saa, sax);
			ptcl_frc_04(dem, yy3, vv3, og3, ff3, fm3, saa, sax, uu3, ppp);
			
			ptcl_vel(dem, vv1, vv2, vv3, og1, og2, og3, cf1, cf2, cf3, cm1, cm2, cm3, ff1, ff2, ff3, fm1, fm2, fm3, &sum);
			ptcl_pos(yy2, yy3, vv2, vv3, th2, th3, og2, og3);	
			
			sum=sqrt(sum/(double)(para.np));
			
			if(ii==0) sum=1;
			ii++;
		}
		ptcl_lst(yy3, demc, nxt);
		ptcl_col(dem, demc, nxt, yy2, yy3, vv3, th2, th3, og3, cf3, cm3, 1);
		ptcl_frc_01(dem, yy3, taa, tax);
		ptcl_frc_02(dem, yy3, smooth,taa, tax, saa, sax);
		ptcl_frc_04(dem, yy3, vv3, og3, ff3, fm3, saa, sax, uu3, ppp);
		ptcl_frc_03(yy3, vv3, og3, aaa, aax, saa, sax, vx3, uu3);
		
		ptcl_vel(dem, vv1, vv2, vv3, og1, og2, og3, cf1, cf2, cf3, cm1, cm2, cm3, ff1, ff2, ff3, fm1, fm2, fm3, &sum);
		ptcl_pos(yy2, yy3, vv2, vv3, th2, th3, og2, og3);
		printf("ii=%d  sum = %le\n", ii, sum);		
		time2=clock();
		tFS+=(time2-time1);
		
		time1=clock();
		// initial_uu(uu3);
		correct_uv (uu3, vx3);
		boundary_uu(uu3);
		calc_div   (uu3, div);
		
		write_data(fname,
				TT, data, 
				uu2, uu3, 
				ppp, div,
				aaa, aax, vx2, vx3, 
				dem,
				yy3, vv3, th3);
		
		memmove_coord(uu1, uu2);
		memmove_coord(uu2, uu3);
		memmove_coord(vx2, vx3);
		
		memcpy(yy1, yy2, (para.np+4)*sizeof(coord));
		memcpy(yy2, yy3, (para.np+4)*sizeof(coord));
		memcpy(vv1, vv2, (para.np+4)*sizeof(coord));
		memcpy(vv2, vv3, (para.np+4)*sizeof(coord));
		memcpy(cf1, cf2, (para.np+4)*sizeof(coord));
		memcpy(ff1, ff2, (para.np+4)*sizeof(coord));
		memcpy(fm1, fm2, (para.np+4)*sizeof(double));
		memcpy(cm1, cm2, (para.np+4)*sizeof(double));
		memcpy(th1, th2, (para.np+4)*sizeof(double));
		memcpy(th2, th3, (para.np+4)*sizeof(double));
		memcpy(og1, og2, (para.np+4)*sizeof(double));
		memcpy(og2, og3, (para.np+4)*sizeof(double));
		time2=clock();
		tUP+=(time2-time1);
	}
	
	printf("  NS time: %f [ms]\n", tNS*1000.0/CLOCKS_PER_SEC);
	printf("  PP time: %f [ms]\n", tPP*1000.0/CLOCKS_PER_SEC);
	printf("  FS time: %f [ms]\n", tFS*1000.0/CLOCKS_PER_SEC);
	printf("  UP time: %f [ms]\n", tUP*1000.0/CLOCKS_PER_SEC);
	
	// printf("  %3.1f sec\t%3.1f%%\n",TT, TT/para.cT*100);

}

