#pragma region extern

extern void boundary_uu(coord *);
extern void boundary_pp(double **);
extern void init_uu(coord *);
extern void init_pp(double **);
extern void memmove_double(double **, double **);
extern void memmove_coord(coord *, coord *);
extern void correct_up(coord *, double **, double **, double **, double **, double **, double **);
extern void init_hev(double *);
extern void init_phir(double **);
// extern void init_phim(double **);
extern void init_phif(double **, double **, double **);
extern void init_lvss(double **, double **, double **);
extern void init_lvsf(double **, double **);
extern void calc_sol_dp(double ***, double ***, double ***, double ***, double ***, pois_fnc *, bicg_fnc *, double **, double **, double **, double **);

extern void calc_NSeq(coord *, coord *, coord *, double **, coord *, double **, double **,double **, double **, coord *, visc_fnc *, visc_fnc *, coord *);
extern void calc_phim(double *, double **, double **, double **, double **, double **, double **, int);
extern void calc_phif(coord *, double **, double **, double **, double **, double **, coord *, coord *, coord *, double **, double **, double **);
extern void calc_phit(double **, double **, double **, double **);
extern void calc_surf(double **, double **, double **, double **, double **, coord *, coord *, coord *, coord *, coord *, coord *, double **, coord *);
// extern void calc_lvsm(double **, double **, double);
extern void calc_lvsf(double **, double **, double **, double **, double**, double**, double**);


// new st
extern void init_vvv(coord *);
extern void init_phim(double **, coord1 *);
extern void init_dia(dem_fnc *);
extern void init_yy(dem_fnc *, coord1 *);
extern void init_vv3(coord1 *);
extern void calc_ext(coord *, coord *, double **, double **);
extern void calc_fp(double **pp, double **dl, double **lv, coord1 *yyy, coord1 *ff3,  double *fm3, coord1 *pf3,  double *pm3, coord1 *vf3,  double *vm3, tensor *tau, coord  *afp,  double **amp, coord  *afv,  double **amv);
extern void calc_ss_tau(coord *, double **, tensor *, tensor *);
extern void calc_tau2(double **phit, tensor *sse, tensor *tau);
extern void calc_ext_ss(tensor *sss, tensor *sse, double **phir, double **phim, double **lvr0, double **lvm3);

extern void ptcl_lst(coord1 *, dem_cell **, int *);
extern void ptcl_col(dem_fnc *, dem_cell **, int *nxt, coord1 *, coord1 *, coord1 *, double *, double *, double *, coord1 *, double *, int);
extern void calc_lvsm(double **, double **, coord1 *, coord1 * ,double *);
extern void calc_vvv(coord *, coord1 *, coord1 *, double *);
extern void ptcl_vel( dem_fnc *, 
	coord1 *, coord1 *, coord1 *, 
	double *, double *, double *, 
	coord1 *, coord1 *, coord1 *, 
	double *, double *, double *, 
	coord1 *, coord1 *, coord1 *, 
	double *, double *, double *,
	coord1 *, coord1 *, coord1 *,
	double *, double *, double *,
	double *);
extern void ptcl_pos(
	coord1 *, coord1 *, 
	coord1 *, coord1 *, 
	double *, double *,
	double *, double *);

extern void check_nan_all(
    coord   *, coord   *, coord   *, coord   *,
    double **, double **, double **, double **,
    double **, double **, double **, double **,
    double **, double **,
    double **, double **, double **, double **,
    double **, double **, double **, double **,
    coord *, coord *, coord *, coord *, coord *, coord *, coord *,
    coord *, coord *, coord *,
    coord1 *, 
    coord1 *, coord1 *, coord1 *,
    coord1 *, coord1 *, coord1 *,
    double *, double *, double *,
    double *, double *, double *,
    coord1 *, coord1 *, coord1 *,
    coord1 *, coord1 *, coord1 *,
    double *, double *, double *,
    double *, double *, double *
);
extern void calc_stp(double **lvr0, double **lvm3, double **lvf3, coord *rnf, coord *rns, coord *rnfc, coord *rnfa, coord *rnsc, coord *rnsa, coord *rnft, coord *rnfr, coord1 *cpx, coord1 *rnt, coord1 *stp, coord1 *sf3, double *sm3);


#pragma endregion extern

void SMAC(  char   *File, char  *sfile, double **data,
	coord   *uu1, coord   *uu2, coord   *uu3, coord   *adv,
	double **ppp, double ***dpp, double ***div, double ***res, double ***phig2, double ***phig3, double **tmp,
	visc_fnc *vfxx, visc_fnc *vfyy, pois_fnc *pois,	bicg_fnc *bicg, 
	double *hev,  double **dlt, double **lvr0, double **lvm0, double **lvm3, 
	double **phir, double **phim, double **phif, double **phil, double **phit2, double **phit3,
	double **sfd1, double **sfd2, double **sfd3, double **lvf3, 
	coord *rnf, coord *rns, coord *rnfc, coord *rnfa, coord *rnsc, coord *rnsa, coord *rnft, coord *rnfr, coord *flx, 
	coord  *vvv, coord  *euu, coord *sft,
	dem_cell **demc,
	dem_fnc *dem,
	coord1  *yy0,
	coord1  *yy1, coord1 *yy2, coord1 *yy3,
	coord1  *vv1, coord1 *vv2, coord1 *vv3,
	double  *th1, double *th2, double *th3,
	double  *og1, double *og2, double *og3,
	int *nxt,
	coord1   *cf1, coord1  *cf2, coord1  *cf3,
	double   *cm1, double  *cm2, double  *cm3,
	coord1   *ff1, coord1  *ff2, coord1  *ff3,
	double   *fm1, double  *fm2, double  *fm3,
	coord1   *cpx, coord1  *rnt, coord1  *stp, 
	coord1   *sf1, coord1  *sf2, coord1  *sf3, 
	double   *sm1, double  *sm2, double  *sm3,

	tensor    *ss, tensor  *tau, coord   *afp,  coord  *afv, double  **amp, double  **amv,
	coord1   *pf1, coord1  *pf2, coord1  *pf3, coord1  *vf1, coord1   *vf2, coord1   *vf3,
	double   *pm1, double  *pm2, double  *pm3, double  *vm1, double   *vm2, double   *vm3,
	
	tensor    *ss_ue, tensor  *tau_ue, coord   *afp_ue,  coord  *afv_ue, double  **amp_ue, double  **amv_ue,
	coord1   *pf1_ue, coord1  *pf2_ue, coord1  *pf3_ue, coord1  *vf1_ue, coord1   *vf2_ue, coord1   *vf3_ue,
	double   *pm1_ue, double  *pm2_ue, double  *pm3_ue, double  *vm1_ue, double   *vm2_ue, double   *vm3_ue,

	tensor       *sse, tensor  *tau_sse, coord   *afp_sse,  coord  *afv_sse, double  **amp_sse, double  **amv_sse,
	coord1   *pf1_sse, coord1  *pf2_sse, coord1  *pf3_sse, coord1  *vf1_sse, coord1   *vf2_sse, coord1   *vf3_sse,
	double   *pm1_sse, double  *pm2_sse, double  *pm3_sse, double  *vm1_sse, double   *vm2_sse, double   *vm3_sse,
	
	tensor       *taue, coord   *afp_taue,  coord  *afv_taue, double  **amp_taue, double **amv_taue,
	coord1   *pf1_taue, coord1  *pf2_taue, coord1  *pf3_taue, coord1  *vf1_taue, coord1   *vf2_taue, coord1   *vf3_taue,
	double   *pm1_taue, double  *pm2_taue, double  *pm3_taue, double  *vm1_taue, double   *vm2_taue, double   *vm3_taue	
	)
{	
	int cn;
	char fname[256], sys[256], dname[256];
	int ii;
	double TT;
	int numd=100;
	double sum;	
	int rpm = para.og*60/(2*pi);
	time_t time1, time2;
	time_t time3, time4;
	time_t tNS=0, tPP=0, tFS=0, tUP=0;	
	time_t tlvsm=0, tphim=0, tphif=0, tphit=0, tlvsf=0, tsurf=0,tcheck=0;
		
	
	cn=strrchr(File,'.')-File;
	strncpy(fname, File, cn);
	fname[cn]='\0';
	printf("%f\n", para.og);
	printf("rpm: %f, %d\n", para.og*60/(2*pi),rpm);

    snprintf(dname, sizeof(dname),"results/csv/tautensor_bicg_mu%.2eNx%dNy%ddT%.2e", para.mu1, para.nx, para.ny, para.dT);
	sprintf(sys,"mkdir -p %s\n", dname);
	system(sys);
	sprintf(sys,"cp %s %s/.\n",sfile, dname);
	system(sys);
	
	
	init_uu(uu1);
	init_uu(uu2);
	init_uu(uu3);
	init_vvv(vvv);
	
	init_pp(ppp);
	init_dia(dem);
	init_yy(dem, yy3);
	init_vv3(vv1);
	init_vv3(vv2);
	init_vv3(vv3);

	printf("yy3_xx:%3.9f, yy3_yy:%3.9f ,th3:%3.9f\n", yy3->xx[0],  yy3->yy[0], th3[0]);


	memmove(yy2->xx, yy3->xx, (para.np+4)*sizeof(double));
	memmove(yy2->yy, yy3->yy, (para.np+4)*sizeof(double));
	memmove(yy1->xx, yy3->xx, (para.np+4)*sizeof(double));
	memmove(yy1->yy, yy3->yy, (para.np+4)*sizeof(double));
	memmove(yy0->xx, yy3->xx, (para.np+4)*sizeof(double));
	memmove(yy0->yy, yy3->yy, (para.np+4)*sizeof(double));

	init_hev(hev);
	init_phir(phir);
	init_lvss(phir, tmp, lvr0);
	init_phim(phim,yy3);
	init_lvss(phim, tmp, lvm3);
	memmove_double(lvm0, lvm3);
	
	calc_lvsm(lvm0, lvm3, yy0, yy3, th3);
	calc_phim(hev, phir, phim, phif, phit3, dlt, lvm3, 0);
	init_phif(phir, phim, phif);
	memmove_double(phit3, phif);
	calc_phif(uu3, phir, phim, phif, phil, phit3, rnf, rns, flx, sfd1, sfd2, sfd3);
	calc_phit(phir, phim, phif, phit3);
	calc_lvsf(phir, phim, phil, phit3, sfd3, tmp, lvf3);

	#pragma region Forcalc_fp
	//pattern1
	calc_ss_tau(uu3, phit3, ss, tau);
	calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3,pm3,vf3,vm3,tau,afp,amp,afv,amv);
	// pattern2
	calc_ext(uu3, euu, phim, lvm3);
	calc_ss_tau(euu, phit3, ss_ue, tau_ue);
	calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_ue,pm3_ue,vf3_ue,vm3_ue,tau_ue,afp_ue,amp_ue,afv_ue,amv_ue);

	// pattern3
	// calc_ss_tau(uu3, phit3, ss, tau);
	calc_ext_ss(ss, sse, phir, phim, lvr0,lvm3);
	calc_tau2(phit3, sse, tau_sse);
	calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_sse,pm3_sse,vf3_sse,vm3_sse,tau_sse,afp_sse,amp_sse,afv_sse,amv_sse);

	// pattern4
	// calc_ss_tau(uu3, phit3, ss, tau);
	calc_ext_ss(tau, taue, phir, phim, lvr0,lvm3);
	calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_taue,pm3_taue,vf3_taue,vm3_taue,taue,afp_taue,amp_taue,afv_taue,amv_taue);
	#pragma endregion Forcalc_fp

	calc_stp(lvr0, lvm3, lvf3, rnf, rns, rnfc, rnfa, rnsc, rnsa, rnft, rnfr, cpx, rnt, stp, sf3, sm3);
	ptcl_lst(yy3, demc, nxt);
	ptcl_col(dem, demc, nxt, yy2, yy3, vv3, th2, th3, og3, cf3, cm3, 1);
	printf("yy3_xx:%3.9f, yy3_yy:%3.9f ,th3:%3.9f\n", yy3->xx[0],  yy3->yy[0], th3[0]);

	write_data(File, fname, dname, 
		0, data, uu2, uu3, ppp, div[0], phir, phim, phif, phit2, phit3, dlt, lvm3, 
		vvv, euu, sft, sfd3, lvf3, 
		yy3, vv3, th3, og3, ff3, pf3, vf3, cf3, fm3, pm3, vm3, cm3, 
		ss, tau, afp, afv, amp, amv, 
		ss_ue, tau_ue, afp_ue, afv_ue, amp_ue, amv_ue, pf3_ue, vf3_ue, pm3_ue, vm3_ue, 
		sse, tau_sse, afp_sse, afv_sse, amp_sse, amv_sse, pf3_sse, vf3_sse, pm3_sse, vm3_sse, 
		taue, afp_taue, afv_taue, amp_taue, amv_taue, pf3_taue, vf3_taue, pm3_taue, vm3_taue, 
		rnf, rns, rnfc, rnfa, rnsc, rnsa,
		cpx, rnt, stp, sf3, sm3
	);

	
	puts("");
	puts("  calculating...");
	TT=0.0;
	while (TT <para.cT){
		TT+=para.dT;
		printf("TT = %le\n", TT);
		// for(ii=0; ii<=TT/para.cT*numd; ii++){
		// 	if(TT/para.cT*numd-ii<para.dT/para.cT*numd){
		// 		printf("  %3.3f sec\t%3.1f%%\n", TT, TT/para.cT*100);
		// 		printf("yy3_xx:%3.9f, yy3_yy:%3.9f ,th3:%3.9f\n", yy3->xx[0],  yy3->yy[0], th3[0]);
		// 		printf("vvv_xx:%3.9f, vvv_yy:%3.9f ,og3:%3.9f\n", vv3->xx[0],  vv3->yy[0], og3[0]);
		// 	}
		// }

		printf("yy3_xx:%3.9f, yy3_yy:%3.9f ,th3:%3.9f\n", yy3->xx[0],  yy3->yy[0], th3[0]);
		printf("vvv_xx:%3.9f, vvv_yy:%3.9f ,og3:%3.9f\n", vv3->xx[0],  vv3->yy[0], og3[0]);
		printf("  pf3 xx: %3.6f,  pf3 yy: %3.6f, pm3: %3.6f \n", pf3->xx[0], pf3->yy[0], pm3[0]);
		printf("  vf3 xx: %3.6f,  vf3 yy: %3.6f, vm3: %3.6f \n", vf3->xx[0], vf3->yy[0], vm3[0]);
		printf("  cf3 xx: %3.6f,  cf3 yy: %3.6f, cm3: %3.6f \n", cf3->xx[0], cf3->yy[0], cm3[0]);
		printf("  sf3 xx: %3.6f,  sf3 yy: %3.6f, sm3: %3.6f \n\n", sf3->xx[0], sf3->yy[0], sm3[0]);
		
		
		time1=clock();
		#pragma region Forcalc_fp
		//pattern1
		calc_ss_tau(uu3, phit3, ss, tau);
		calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3,pm3,vf3,vm3,tau,afp,amp,afv,amv);
		// pattern2
		calc_ext(uu3, euu, phim, lvm3);
		calc_ss_tau(euu, phit3, ss_ue, tau_ue);
		calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_ue,pm3_ue,vf3_ue,vm3_ue,tau_ue,afp_ue,amp_ue,afv_ue,amv_ue);

		// pattern3
		// calc_ss_tau(uu3, phit3, ss, tau);
		calc_ext_ss(ss, sse, phir, phim, lvr0,lvm3);
		calc_tau2(phit3, sse, tau_sse);
		calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_sse,pm3_sse,vf3_sse,vm3_sse,tau_sse,afp_sse,amp_sse,afv_sse,amv_sse);

		// pattern4
		// calc_ss_tau(uu3, phit3, ss, tau);
		calc_ext_ss(tau, taue, phir, phim, lvr0,lvm3);
		calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_taue,pm3_taue,vf3_taue,vm3_taue,taue,afp_taue,amp_taue,afv_taue,amv_taue);
		#pragma endregion Forcalc_fp
		calc_stp(lvr0, lvm3, lvf3, rnf, rns, rnfc, rnfa, rnsc, rnsa, rnft, rnfr, cpx, rnt, stp, sf3, sm3);

		ptcl_lst(yy2, demc, nxt);
		ptcl_col(dem, demc, nxt, yy1, yy2, vv2, th1, th2, og2, cf2, cm2, 1);
		
		ii=0;
		sum=1;
		while (sum>para.Ep*1.0e-3 && ii < 3){
			sum=0;
			// printf("loop_calc_lvsm\n");
			calc_lvsm(lvm0, lvm3, yy0, yy3, th3);
			calc_phim(hev, phir, phim, phif, phit3, dlt, lvm3, 1);
			#pragma region Forcalc_fp
			//pattern1
			calc_ss_tau(uu3, phit3, ss, tau);
			calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3,pm3,vf3,vm3,tau,afp,amp,afv,amv);
			// pattern2
			calc_ext(uu3, euu, phim, lvm3);
			calc_ss_tau(euu, phit3, ss_ue, tau_ue);
			calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_ue,pm3_ue,vf3_ue,vm3_ue,tau_ue,afp_ue,amp_ue,afv_ue,amv_ue);

			// pattern3
			// calc_ss_tau(uu3, phit3, ss, tau);
			calc_ext_ss(ss, sse, phir, phim, lvr0,lvm3);
			calc_tau2(phit3, sse, tau_sse);
			calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_sse,pm3_sse,vf3_sse,vm3_sse,tau_sse,afp_sse,amp_sse,afv_sse,amv_sse);

			// pattern4
			// calc_ss_tau(uu3, phit3, ss, tau);
			calc_ext_ss(tau, taue, phir, phim, lvr0,lvm3);
			calc_fp(ppp,dlt,lvm3,yy3,ff3,fm3,pf3_taue,pm3_taue,vf3_taue,vm3_taue,taue,afp_taue,amp_taue,afv_taue,amv_taue);
			#pragma endregion Forcalc_fp

			calc_stp(lvr0, lvm3, lvf3, rnf, rns, rnfc, rnfa, rnsc, rnsa, rnft, rnfr, cpx, rnt, stp, sf3, sm3);
			ptcl_lst(yy3, demc, nxt);
			// printf("loop_ptcl_col\n");
			ptcl_col(dem, demc, nxt, yy2, yy3, vv3, th2, th3, og3, cf3, cm3, 0);
			ptcl_vel(dem, vv1, vv2, vv3, og1, og2, og3, cf1, cf2, cf3, cm1, cm2, cm3, ff1, ff2, ff3, fm1, fm2, fm3, sf1, sf2, sf3, sm1, sm2, sm3, &sum);
			ptcl_pos(yy2, yy3, vv2, vv3, th2, th3, og2, og3);
			
			sum=sqrt(sum/(double)(para.np));
			if(ii==0) sum=1;
			ii++;
			if(ii>=50 && ii%10==0){
			printf("yy3_xx:%3.9f, yy3_yy:%3.9f ,th3:%3.9f\n", yy3->xx[0],  yy3->yy[0], th3[0]);
			printf("vvv_xx:%3.9f, vvv_yy:%3.9f ,og3:%3.9f\n", vv3->xx[0],  vv3->yy[0], og3[0]);
			printf("  ff3 xx: %3.6f,  ff3 yy: %3.6f, fm3: %3.6f \n", ff3->xx[0], ff3->yy[0], fm3[0]);
			printf("  cf3 xx: %3.6f,  cf3 yy: %3.6f, cm3: %3.6f \n", cf3->xx[0], cf3->yy[0], cm3[0]);
			printf("  sf3 xx: %3.6f,  sf3 yy: %3.6f, sm3: %3.6f \n\n", sf3->xx[0], sf3->yy[0], sm3[0]);	
		}
		}
		printf("ii_lvsm_loop:%d\n",ii);
		if(ii>=50){
			printf("yy3_xx:%3.9f, yy3_yy:%3.9f ,th3:%3.9f\n", yy3->xx[0],  yy3->yy[0], th3[0]);
			printf("vvv_xx:%3.9f, vvv_yy:%3.9f ,og3:%3.9f\n", vv3->xx[0],  vv3->yy[0], og3[0]);
			printf("  ff3 xx: %3.6f,  ff3 yy: %3.6f, fm3: %3.6f \n", ff3->xx[0], ff3->yy[0], fm3[0]);
			printf("  cf3 xx: %3.6f,  cf3 yy: %3.6f, cm3: %3.6f \n", cf3->xx[0], cf3->yy[0], cm3[0]);
			printf("  sf3 xx: %3.6f,  sf3 yy: %3.6f, sm3: %3.6f \n\n", sf3->xx[0], sf3->yy[0], sm3[0]);
						
		}		
		// // ( 1 ) calculation of N.-S. eq.
		time1=clock();
		time3=clock();
		calc_lvsm(lvm0, lvm3, yy0, yy3, th3);
		time4=clock();
		tlvsm+=(time4-time3);
		time3=clock();		
		calc_phim(hev, phir, phim, phif, phit3, dlt, lvm3, 1);
		time4=clock();
		tphim+=(time4-time3);
		time3=clock();
		calc_phif(uu3, phir, phim, phif, phil, phit3, rnf, rns, flx, sfd1, sfd2, sfd3);
		time4=clock();
		tphif+=(time4-time3);
		time3=clock();
		calc_phit(phir, phim, phif, phit3);
		time4=clock();
		tphit+=(time4-time3);
		time3=clock();
		calc_lvsf(phir, phim, phil, phit3, sfd3, tmp, lvf3);
		time4=clock();
		tlvsf+=(time4-time3);
		time3=clock();
		calc_surf(phir, phim, lvr0, lvm3, lvf3, rnf, rns, rnfc, rnfa, rnsc, rnsa, phit3, sft);
		time4=clock();
		tsurf+=(time4-time3);
		time4=clock();

		
		

		calc_vvv(vvv, yy3, vv3, og3);		
		time2=clock();
		tFS+=(time2-time1);

		time1=clock();
		calc_NSeq(uu1, uu2, uu3, ppp, adv, phir, phim, phit2, phit3, vvv, vfxx, vfyy, sft);
		time2=clock();

		tNS+=(time2-time1);		
		
		// // ( 2 ) calculation of continuity eq.
		time1=clock();		
		calc_div   (uu3, div[0]);
		calc_sol_dp(dpp, div, res, phig2, phig3, pois, bicg, phir, phim, phit2, phit3);	
		correct_up (uu3, ppp, dpp[0], phir, phim, phit2, phit3);
		boundary_uu(uu3);
		boundary_pp(ppp);
		time2=clock();
		tPP+=(time2-time1);

		time1=clock();
		write_data(File, fname, dname, 
			TT, data, uu2, uu3, ppp, div[0], phir, phim, phif, phit2, phit3, dlt, lvm3, 
			vvv, euu, sft, sfd3, lvf3, 
			yy3, vv3, th3, og3, ff3, pf3, vf3, cf3, fm3, pm3, vm3, cm3, 
			ss, tau, afp, afv, amp, amv, 
			ss_ue, tau_ue, afp_ue, afv_ue, amp_ue, amv_ue, pf3_ue, vf3_ue, pm3_ue, vm3_ue, 
			sse, tau_sse, afp_sse, afv_sse, amp_sse, amv_sse, pf3_sse, vf3_sse, pm3_sse, vm3_sse, 
			taue, afp_taue, afv_taue, amp_taue, amv_taue, pf3_taue, vf3_taue, pm3_taue, vm3_taue, 
			rnf, rns, rnfc, rnfa, rnsc, rnsa,
			cpx, rnt, stp, sf3, sm3
		);
		time3=clock();
		check_nan_all(
			uu1, uu2, uu3, adv,
			ppp, dpp[0], div[0], tmp,
			dlt, lvr0, lvm0, lvm3,
			phir, phim,
			phif, phil, phit2, phit3,
			sfd1, sfd2, sfd3, lvf3,
			rnf, rns, rnfc, rnfa, rnsc, rnsa, flx,
			vvv, euu, sft,
			yy0,
			yy1, yy2, yy3,
			vv1, vv2, vv3,
			th1, th2, th3,
			og1, og2, og3,
			cf1, cf2, cf3,
			ff1, ff2, ff3,
			cm1, cm2, cm3,
			fm1, fm2, fm3
		);
		time4=clock();
		tcheck+=(time4-time3);
		
		memmove_coord(uu1, uu2);
		memmove_coord(uu2, uu3);
		memmove_double(phit2, phit3);
		memmove(yy1->xx, yy2->xx, (para.np+4)*sizeof(double));
		memmove(yy2->xx, yy3->xx, (para.np+4)*sizeof(double));
		memmove(yy1->yy, yy2->yy, (para.np+4)*sizeof(double));
		memmove(yy2->yy, yy3->yy, (para.np+4)*sizeof(double));
		memmove(vv1->xx, vv2->xx, (para.np+4)*sizeof(double));		
		memmove(vv2->xx, vv3->xx, (para.np+4)*sizeof(double));
		memmove(vv1->yy, vv2->yy, (para.np+4)*sizeof(double));
		memmove(vv2->yy, vv3->yy, (para.np+4)*sizeof(double));
		memmove(cf1->xx, cf2->xx, (para.np+4)*sizeof(double));
		memmove(cf2->xx, cf3->xx, (para.np+4)*sizeof(double));
		memmove(cf1->yy, cf2->yy, (para.np+4)*sizeof(double));		
		memmove(cf2->yy, cf3->yy, (para.np+4)*sizeof(double));
		memmove(ff1->xx, ff2->xx, (para.np+4)*sizeof(double));
		memmove(ff2->xx, ff3->xx, (para.np+4)*sizeof(double));
		memmove(ff1->yy, ff2->yy, (para.np+4)*sizeof(double));
		memmove(ff2->yy, ff3->yy, (para.np+4)*sizeof(double));

		memmove(pf1->xx, pf2->xx, (para.np+4)*sizeof(double));
		memmove(pf2->xx, pf3->xx, (para.np+4)*sizeof(double));
		memmove(pf1->yy, pf2->yy, (para.np+4)*sizeof(double));
		memmove(pf2->yy, pf3->yy, (para.np+4)*sizeof(double));
		memmove(vf1->xx, vf2->xx, (para.np+4)*sizeof(double));
		memmove(vf2->xx, vf3->xx, (para.np+4)*sizeof(double));
		memmove(vf1->yy, vf2->yy, (para.np+4)*sizeof(double));
		memmove(vf2->yy, vf3->yy, (para.np+4)*sizeof(double));

		memmove(sf1->xx, sf2->xx, (para.np+4)*sizeof(double));
		memmove(sf2->xx, sf3->xx, (para.np+4)*sizeof(double));
		memmove(sf1->yy, sf2->yy, (para.np+4)*sizeof(double));
		memmove(sf2->yy, sf3->yy, (para.np+4)*sizeof(double));			
		
		memcpy(fm1, fm2, (para.np+4)*sizeof(double));
		memcpy(fm2, fm3, (para.np+4)*sizeof(double));

		memcpy(pm1, pm2, (para.np+4)*sizeof(double));
		memcpy(pm2, pm3, (para.np+4)*sizeof(double));
		memcpy(vm1, vm2, (para.np+4)*sizeof(double));
		memcpy(vm2, vm3, (para.np+4)*sizeof(double));
		
		memcpy(sm1, sm2, (para.np+4)*sizeof(double));
		memcpy(sm2, sm3, (para.np+4)*sizeof(double));
		memcpy(cm1, cm2, (para.np+4)*sizeof(double));
		memcpy(cm2, cm3, (para.np+4)*sizeof(double));
		memcpy(th1, th2, (para.np+4)*sizeof(double));
		memcpy(th2, th3, (para.np+4)*sizeof(double));
		memcpy(og1, og2, (para.np+4)*sizeof(double));
		memcpy(og2, og3, (para.np+4)*sizeof(double));


		memmove(pf1_ue->xx, pf2_ue->xx, (para.np+4)*sizeof(double));
		memmove(pf2_ue->xx, pf3_ue->xx, (para.np+4)*sizeof(double));
		memmove(pf1_ue->yy, pf2_ue->yy, (para.np+4)*sizeof(double));
		memmove(pf2_ue->yy, pf3_ue->yy, (para.np+4)*sizeof(double));
		memmove(vf1_ue->xx, vf2_ue->xx, (para.np+4)*sizeof(double));
		memmove(vf2_ue->xx, vf3_ue->xx, (para.np+4)*sizeof(double));
		memmove(vf1_ue->yy, vf2_ue->yy, (para.np+4)*sizeof(double));
		memmove(vf2_ue->yy, vf3_ue->yy, (para.np+4)*sizeof(double));
		memcpy(pm1_ue, pm2_ue, (para.np+4)*sizeof(double));
		memcpy(pm2_ue, pm3_ue, (para.np+4)*sizeof(double));
		memcpy(vm1_ue, vm2_ue, (para.np+4)*sizeof(double));
		memcpy(vm2_ue, vm3_ue, (para.np+4)*sizeof(double));

		memmove(pf1_sse->xx, pf2_sse->xx, (para.np+4)*sizeof(double));
		memmove(pf2_sse->xx, pf3_sse->xx, (para.np+4)*sizeof(double));
		memmove(pf1_sse->yy, pf2_sse->yy, (para.np+4)*sizeof(double));
		memmove(pf2_sse->yy, pf3_sse->yy, (para.np+4)*sizeof(double));
		memmove(vf1_sse->xx, vf2_sse->xx, (para.np+4)*sizeof(double));
		memmove(vf2_sse->xx, vf3_sse->xx, (para.np+4)*sizeof(double));
		memmove(vf1_sse->yy, vf2_sse->yy, (para.np+4)*sizeof(double));
		memmove(vf2_sse->yy, vf3_sse->yy, (para.np+4)*sizeof(double));
		memcpy(pm1_sse, pm2_sse, (para.np+4)*sizeof(double));
		memcpy(pm2_sse, pm3_sse, (para.np+4)*sizeof(double));
		memcpy(vm1_sse, vm2_sse, (para.np+4)*sizeof(double));
		memcpy(vm2_sse, vm3_sse, (para.np+4)*sizeof(double));

		memmove(pf1_taue->xx, pf2_taue->xx, (para.np+4)*sizeof(double));
		memmove(pf2_taue->xx, pf3_taue->xx, (para.np+4)*sizeof(double));
		memmove(pf1_taue->yy, pf2_taue->yy, (para.np+4)*sizeof(double));
		memmove(pf2_taue->yy, pf3_taue->yy, (para.np+4)*sizeof(double));
		memmove(vf1_taue->xx, vf2_taue->xx, (para.np+4)*sizeof(double));
		memmove(vf2_taue->xx, vf3_taue->xx, (para.np+4)*sizeof(double));
		memmove(vf1_taue->yy, vf2_taue->yy, (para.np+4)*sizeof(double));
		memmove(vf2_taue->yy, vf3_taue->yy, (para.np+4)*sizeof(double));
		memcpy(pm1_taue, pm2_taue, (para.np+4)*sizeof(double));
		memcpy(pm2_taue, pm3_taue, (para.np+4)*sizeof(double));
		memcpy(vm1_taue, vm2_taue, (para.np+4)*sizeof(double));
		memcpy(vm2_taue, vm3_taue, (para.np+4)*sizeof(double));	


		time2=clock();
		tUP+=(time2-time1);
		
		for(ii=0; ii<=TT/para.cT*numd; ii++){
			if(TT/para.cT*numd-ii<para.dT/para.cT*numd){
				printf("  FS time: %ld [s]\n", tFS/CLOCKS_PER_SEC);	
				printf("  NS time: %ld [s]\n", tNS/CLOCKS_PER_SEC);
				printf("  PP time: %ld [s]\n", tPP/CLOCKS_PER_SEC);
				printf("  UP time: %ld [s]\n\n", tUP/CLOCKS_PER_SEC);

				printf("  lvsm time: %ld [s]\n", tlvsm/CLOCKS_PER_SEC);		
				printf("  phim time: %ld [s]\n", tphim/CLOCKS_PER_SEC);		
				printf("  phif time: %ld [s]\n", tphif/CLOCKS_PER_SEC);		
				printf("  phit time: %ld [s]\n", tphit/CLOCKS_PER_SEC);		
				printf("  lvsf time: %ld [s]\n", tlvsf/CLOCKS_PER_SEC);		
				printf("  surf time: %ld [s]\n", tsurf/CLOCKS_PER_SEC);		
				printf("  check time:%ld [s]\n\n",tcheck/CLOCKS_PER_SEC);	
			}
		}
	}
	
	printf("  FS time: %ld [s]\n", tFS/CLOCKS_PER_SEC);	
	printf("  NS time: %ld [s]\n", tNS/CLOCKS_PER_SEC);
	printf("  PP time: %ld [s]\n", tPP/CLOCKS_PER_SEC);
	printf("  UP time: %ld [s]\n\n", tUP/CLOCKS_PER_SEC);	

	printf("  lvsm time: %ld [s]\n", tlvsm/CLOCKS_PER_SEC);		
	printf("  phim time: %ld [s]\n", tphim/CLOCKS_PER_SEC);		
	printf("  phif time: %ld [s]\n", tphif/CLOCKS_PER_SEC);		
	printf("  phit time: %ld [s]\n", tphit/CLOCKS_PER_SEC);		
	printf("  lvsf time: %ld [s]\n", tlvsf/CLOCKS_PER_SEC);		
	printf("  surf time: %ld [s]\n", tsurf/CLOCKS_PER_SEC);		
	printf("  check time: %ld [s]\n\n",tcheck/CLOCKS_PER_SEC);	

	printf("  %3.1f sec\t%3.1f%%\n",TT, TT/para.cT*100);

}

