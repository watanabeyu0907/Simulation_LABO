// --------------------------------------------------
// 
// SMAC simulation
// 
// 2021/02/01 Tomoaki Watamura @ Osaka UNIV.
//
// --------------------------------------------------

# include "watasys.h"
# include "const.c"

// input
# include "read_set.c"

// // output
# include "write_data.c"
# include "write_core.c"
# include "write_stat.c"
# include "monitr_div.c"
# include "monitr_bud.c"
# include "monitr_phi.c"

// // smac core
# include "SMAC.c"

# include "memmove_double.c"
# include "memmove_coord.c"
# include "get_smd.c"
# include "get_hev.c"

# include "calc_NSeq.c"
# include "calc_NSeq0_xx.c"
# include "calc_NSeq0_yy.c"
# include "calc_NSeq1_xx.c"
# include "calc_NSeq1_yy.c"
# include "calc_NSeq2_xx.c"
# include "calc_NSeq2_yy.c"

# include "calc_ext.c"
# include "calc_lvsm.c"
# include "calc_lvsf.c"
# include "calc_phim.c"
# include "calc_phif.c"
# include "calc_phit.c"
# include "calc_surf.c"
# include "calc_nrml.c"

// calc pressure
# include "calc_soldp.c"
# include "calc_soldp_sor.c"
# include "calc_soldp_bicg.c"
# include "calc_soldp_mgsor.c"
# include "calc_soldp_mgcg.c"
# include "calc_soldp_mgbicg.c"


# include "calc_dp_adj.c"
# include "calc_div.c"
# include "calc_div_rms.c"
# include "correct_up.c"

# include "init_uu.c"
// # include "init_vv.c"
# include "init_pp.c"
# include "init_hev.c"
# include "init_phim.c"
# include "init_phir.c"
# include "init_phif.c"
# include "init_lvss.c"
# include "init_lvsf.c"

# include "boundary_uu.c"
# include "boundary_pp.c"
# include "boundary_lvs.c"
# include "boundary_bicg.c"

// calc energy budget
# include "calc_bud1.c"
# include "calc_bud2.c"
# include "calc_bud3.c"
# include "calc_bud4.c"
# include "calc_bud5.c"
# include "calc_bud6.c"
# include "calc_bud7.c"




// new st
# include "init_vvv.c"
# include "init_dia.c"
# include "init_yy.c"
# include "init_vv3.c"
# include "calc_fp.c"
# include "ptcl_lst.c"
# include "ptcl_col.c"

# include "calc_vvv.c"
# include "ptcl_vel.c"
# include "ptcl_pos.c"
# include "check_nan_all.c"
# include "calc_stp.c"
# include "calc_ss_tau.c"

# include "calc_ext_ss.c"
# include "calc_tau2.c"




int main(int argc, char *argv[])
{
	char out[256]="test2d.csv";
	char set[256]="set_cavity.csv";
	char ch, *tch;

	int count=0;
	#pragma region Declearation_old_variables_20260514	
	coord  uu1, uu2, uu3; // at cell surface
	coord  adv;
	coord  vvv;
	coord  euu;
	coord  sft;

	// double **ppp, **dpp, **div, **tmp; // at cell centre
	
	double **ppp, **tmp; // at cell centre
	double ***dpp, ***div, ***res; // at cell centre
	double ***phig2, ***phig3;
	
	double **phim, **phir, **phif, **phil;
	double **phit2, **phit3;
	double **sfd1, **sfd2, **sfd3;
	double **dlt;
	double **lvm0, **lvm3;
	double **lvs0, **lvf3;
	
	// normal vector
	coord rnf, rns;		// at cell surface
	coord rnfc, rnsc;	// at cell centre
	coord rnfa, rnsa;	// at cell apex
	coord rnft;	// at cell top
	coord rnfr; // at cell right

	coord flx;
	
	pois_fnc *pois; //modified
	bicg_fnc  bicg;
	visc_fnc  vfxx, vfyy;
	
	dem_cell **demc;
	
	// Lagrangian
	dem_fnc *dem;
	coord1   yy0;
	coord1   yy1, yy2, yy3;
	coord1   vv1, vv2, vv3;
	coord1   cf1, cf2, cf3;
	coord1   ff1, ff2, ff3;
	double  *th1, *th2, *th3;
	double  *og1, *og2, *og3;
	double  *cm1, *cm2, *cm3;
	double  *fm1, *fm2, *fm3;
	int     *nxt;
	double  ss_e;

	// new
	// coord rntc, rnta, stpc, stpa;

	coord1  cpx,  rnt,  stp;
	coord1  sf1,  sf2,  sf3;
	double *sm1, *sm2, *sm3;
	double **data;
	double *hev;
	int jj, lv;
	time_t time1, time2;
	double time3, time4;
	#pragma endregion Declearation_old_variables_20260514

	#pragma region Declearation_New_variables_20260514
	tensor ss,    tau;
	coord  afp,   afv;
	double **amp, **amv;
	coord1 pf1,   vf1;
	coord1 pf2,   vf2;
	coord1 pf3,   vf3;
	double *pm1, *vm1;
	double *pm2, *vm2;
	double *pm3, *vm3;


	tensor ss_ue,   tau_ue;
	coord  afp_ue,  afv_ue;
	double **amp_ue, **amv_ue;
	coord1 pf1_ue,   vf1_ue;
	coord1 pf2_ue,   vf2_ue;
	coord1 pf3_ue,   vf3_ue;
	double *pm1_ue, *vm1_ue;
	double *pm2_ue, *vm2_ue;
	double *pm3_ue, *vm3_ue;

	tensor sse,   tau_sse;
	coord  afp_sse,  afv_sse;
	double **amp_sse, **amv_sse;
	coord1 pf1_sse,   vf1_sse;
	coord1 pf2_sse,   vf2_sse;
	coord1 pf3_sse,   vf3_sse;
	double *pm1_sse, *vm1_sse;
	double *pm2_sse, *vm2_sse;
	double *pm3_sse, *vm3_sse;

	tensor taue;
	coord  afp_taue,  afv_taue;
	double **amp_taue, **amv_taue;
	coord1 pf1_taue,   vf1_taue;
	coord1 pf2_taue,   vf2_taue;
	coord1 pf3_taue,   vf3_taue;
	double *pm1_taue, *vm1_taue;
	double *pm2_taue, *vm2_taue;
	double *pm3_taue, *vm3_taue;

	#pragma endregion Declearation_New_variables_20260514
	
	#ifdef _OPENMP
	time3 = omp_get_wtime();
	#else
	time1 = clock();
	#endif


	#pragma region read_setting
	if (argc > 1){
		count=0;
		do {
			count++;
			tch = argv[count];
			if (*argv[count] == '-'){
				ch = *(++tch);
				switch (ch){
					case 's':
						count++;
						if(argv[count] != NULL){
							strcpy(set, argv[count]);
							printf("  -s  read parameter\t: %s\n", set);
						}
						break;
						
					case 'o':
						count++;
						if(argv[count] != NULL){
							strcpy(out, argv[count]);
							printf("  -o  read parameter\t: %s\n", out);
						}
						break;
						
					case 'f':
						count++;
						if(argv[count] != NULL){
							fpsnum = atoi(argv[count]);
							printf("  -f  read parameter\t: %d\n", fpsnum);
						}
						break;
						
					case 'n':
						count++;
						if(argv[count] != NULL){
							st_num = atoi(argv[count]);
							printf("  -n  read parameter\t: %d\n", st_num);
						}
						break;
						
					default:
						printf("error on command");
						exit(0);
				}
			}
		}while (count < argc - 1);
	}
	else{
		printf("  cavity.exe -s [setting] -o [output]\n");
		printf("  -s : setting file (default: %s)\n",set);
		printf("  -o : output file (default: %s)\n", out);
		printf("  -f : output frame/sec. (default: %d)\n", fpsnum);
		printf("  -n : output statistic interval (default: %d)\n", st_num);
		exit(-1);
	}
	
	puts("");
	#ifdef _OPENMP
	printf("  thread num in this machine: %d\n", omp_get_max_threads());
	puts("");
	#endif

	
	// read setting file
	read_setting(set);
	// cpypara();
	// set_gpu();
	#pragma endregion read_setting
	
	#pragma region print_parameters
	printf("  lx = %8.3le\n",para.lx);
	printf("  ly = %8.3le\n",para.ly);
	printf("  lz = %8.3le\n",para.lz);
	printf("  wu = %8.3le\n",para.wu);
	printf("  nu1= %8.3le\n",para.mu1/para.ro1);
	printf("  nu2= %8.3le\n",para.mu2/para.ro2);
	printf("  gg = %8.3le\n",para.gg);
	printf("  si = %8.3le\n",para.si);
	printf("  ca = %8.3le\n",para.si);
	printf("  Re = %8.2le\n",para.Re);
	printf("  Cr = %8.2le\n",para.Cr);
	printf("  Ep = %8.2le\n",para.Ep);
	printf("  nx = %8d\n",para.nx);
	printf("  ny = %8d\n",para.ny);
	printf("  nz = %8d\n",para.nz);
	printf("  dx = %5.2le\n",para.dx);
	printf("  dy = %5.2le\n",para.dy);
	printf("  dz = %5.2le\n",para.dz);
	printf("  dt = %5.2le\n",para.dT);
	printf("  ct = %8.3le\n",para.cT);
	printf("  og = %8.3le\n",para.og);
	printf("  ar = %8.3le\n",para.ar);
	printf("  Ri = %8.3le\n",para.Ri);
	printf("  Ro = %8.3le\n",para.Ro);
	puts("");
	#pragma endregion print_parameters

	#pragma region Array_old_variables_20260514
	array1D(hev, hevnum*4+1, double);
	
	array2D(uu1.xx, para.ny+4, para.nx+4, double);
	array2D(uu1.yy, para.ny+4, para.nx+4, double);
	array2D(uu2.xx, para.ny+4, para.nx+4, double);
	array2D(uu2.yy, para.ny+4, para.nx+4, double);
	array2D(uu3.xx, para.ny+4, para.nx+4, double);
	array2D(uu3.yy, para.ny+4, para.nx+4, double);
	array2D(adv.xx, para.ny+4, para.nx+4, double);
	array2D(adv.yy, para.ny+4, para.nx+4, double);
	array2D(vvv.xx, para.ny+4, para.nx+4, double);
	array2D(vvv.yy, para.ny+4, para.nx+4, double);
	array2D(euu.xx, para.ny+4, para.nx+4, double);
	array2D(euu.yy, para.ny+4, para.nx+4, double);
	array2D(sft.xx, para.ny+4, para.nx+4, double);
	array2D(sft.yy, para.ny+4, para.nx+4, double);
	array2D(rnf.xx, para.ny+4, para.nx+4, double);
	array2D(rnf.yy, para.ny+4, para.nx+4, double);
	array2D(rns.xx, para.ny+4, para.nx+4, double);
	array2D(rns.yy, para.ny+4, para.nx+4, double);
	array2D(rnfc.xx, para.ny+4, para.nx+4, double);
	array2D(rnfc.yy, para.ny+4, para.nx+4, double);
	array2D(rnfa.xx, para.ny+4, para.nx+4, double);
	array2D(rnfa.yy, para.ny+4, para.nx+4, double);
	array2D(rnsc.xx, para.ny+4, para.nx+4, double);
	array2D(rnsc.yy, para.ny+4, para.nx+4, double);
	array2D(rnsa.xx, para.ny+4, para.nx+4, double);
	array2D(rnsa.yy, para.ny+4, para.nx+4, double);

	array2D(rnft.xx, para.ny+4, para.nx+4, double);
	array2D(rnft.yy, para.ny+4, para.nx+4, double);
	array2D(rnfr.xx, para.ny+4, para.nx+4, double);
	array2D(rnfr.yy, para.ny+4, para.nx+4, double);

	array2D(flx.xx, para.ny+4, para.nx+4, double);
	array2D(flx.yy, para.ny+4, para.nx+4, double);
	array2D(ppp, para.ny+4, para.nx+4, double);
	array2D(tmp, para.ny+4, para.nx+4, double);
	// array2D(dpp, para.ny+4, para.nx+4, double);
	// array2D(div, para.ny+4, para.nx+4, double);
	array2D(dlt, para.ny+4, para.nx+4, double);
	array2D(lvs0, para.ny+4, para.nx+4, double);
	array2D(lvm0, para.ny+4, para.nx+4, double);
	array2D(lvm3, para.ny+4, para.nx+4, double);
	array2D(lvf3, para.ny+4, para.nx+4, double);
	array2D(sfd1, para.ny+4, para.nx+4, double);
	array2D(sfd2, para.ny+4, para.nx+4, double);
	array2D(sfd3, para.ny+4, para.nx+4, double);
	array2D(phim, para.ny+4, para.nx+4, double);
	array2D(phir, para.ny+4, para.nx+4, double);
	array2D(phif, para.ny+4, para.nx+4, double);
	array2D(phil, para.ny+4, para.nx+4, double);
	array2D(phit2, para.ny+4, para.nx+4, double);
	array2D(phit3, para.ny+4, para.nx+4, double);
	
	
	// array2D(pois.xm, para.ny+4, para.nx+4, double);
	// array2D(pois.xp, para.ny+4, para.nx+4, double);
	// array2D(pois.ym, para.ny+4, para.nx+4, double);
	// array2D(pois.yp, para.ny+4, para.nx+4, double);
	// array2D(pois.cc, para.ny+4, para.nx+4, double);
	// array2D(pois.ic, para.ny+4, para.nx+4, double);

	// array2D(bicg.r0, para.ny+4, para.nx+4, double);
	// array2D(bicg.rr, para.ny+4, para.nx+4, double);
	// array2D(bicg.pp, para.ny+4, para.nx+4, double);
	// array2D(bicg.ee, para.ny+4, para.nx+4, double);
	// array2D(bicg.ap, para.ny+4, para.nx+4, double);
	// array2D(bicg.ae, para.ny+4, para.nx+4, double);
	
	//mgbicg new term	
	pois = (pois_fnc *)calloc(para.level, sizeof(pois_fnc));
	for(lv=0; lv < para.level; lv++){
		pois[lv]. xm = (double **)calloc((para.ny >> lv) + 4, sizeof(double*));
		pois[lv]. xp = (double **)calloc((para.ny >> lv) + 4, sizeof(double*));
		pois[lv]. ym = (double **)calloc((para.ny >> lv) + 4, sizeof(double*));
		pois[lv]. yp = (double **)calloc((para.ny >> lv) + 4, sizeof(double*));
		pois[lv]. cc = (double **)calloc((para.ny >> lv) + 4, sizeof(double*));
		pois[lv]. ic = (double **)calloc((para.ny >> lv) + 4, sizeof(double*));
		for(jj=0; jj < (para.ny >> lv) + 4; jj++){
			pois[lv]. xm[jj] = (double *)calloc((para.nx >> lv) + 4, sizeof(double));
			pois[lv]. xp[jj] = (double *)calloc((para.nx >> lv) + 4, sizeof(double));
			pois[lv]. ym[jj] = (double *)calloc((para.nx >> lv) + 4, sizeof(double));
			pois[lv]. yp[jj] = (double *)calloc((para.nx >> lv) + 4, sizeof(double));
			pois[lv]. cc[jj] = (double *)calloc((para.nx >> lv) + 4, sizeof(double));
			pois[lv]. ic[jj] = (double *)calloc((para.nx >> lv) + 4, sizeof(double));
			
		}
	}
	
	array_mg2D(bicg.rr, para.level, para.ny    , para.nx    );
	array_mg2D(bicg.rt, para.level, para.ny    , para.nx    );
	array_mg2D(bicg.ap, para.level, para.ny    , para.nx    );
	array_mg2D(bicg.at, para.level, para.ny    , para.nx    );
	array2D   (bicg.r0,             para.ny + 4, para.nx + 4, double);
	array2D   (bicg.pp,             para.ny + 4, para.nx + 4, double);
	array2D   (bicg.ee,             para.ny + 4, para.nx + 4, double);
	array2D   (bicg.et,             para.ny + 4, para.nx + 4, double);
	array2D   (bicg.ae,             para.ny + 4, para.nx + 4, double);
	array_mg2D(dpp, para.level, para.ny, para.nx);
	array_mg2D(div, para.level, para.ny, para.nx);
	array_mg2D(res, para.level, para.ny, para.nx);
	array_mg2D(phig2, para.level, para.ny, para.nx);
	array_mg2D(phig3, para.level, para.ny, para.nx);

		
	//mgbicg new term
	
	
	array2D(vfxx.xmxm, para.ny+4, para.nx+4, double);
	array2D(vfxx.xpxp, para.ny+4, para.nx+4, double);
	array2D(vfxx.ymym, para.ny+4, para.nx+4, double);
	array2D(vfxx.ypyp, para.ny+4, para.nx+4, double);
	array2D(vfxx.ymxm, para.ny+4, para.nx+4, double);
	array2D(vfxx.ymxp, para.ny+4, para.nx+4, double);
	array2D(vfxx.ypxm, para.ny+4, para.nx+4, double);
	array2D(vfxx.ypxp, para.ny+4, para.nx+4, double);
	array2D(vfxx.ccxx, para.ny+4, para.nx+4, double);
	array2D(vfxx.ccyy, para.ny+4, para.nx+4, double);
	
	array2D(vfyy.xmxm, para.ny+4, para.nx+4, double);
	array2D(vfyy.xpxp, para.ny+4, para.nx+4, double);
	array2D(vfyy.ymym, para.ny+4, para.nx+4, double);
	array2D(vfyy.ypyp, para.ny+4, para.nx+4, double);
	array2D(vfyy.ymxm, para.ny+4, para.nx+4, double);
	array2D(vfyy.ymxp, para.ny+4, para.nx+4, double);
	array2D(vfyy.ypxm, para.ny+4, para.nx+4, double);
	array2D(vfyy.ypxp, para.ny+4, para.nx+4, double);
	array2D(vfyy.ccxx, para.ny+4, para.nx+4, double);
	array2D(vfyy.ccyy, para.ny+4, para.nx+4, double);
		
	
	// // new array
	array2D(demc, para.cy,   para.cx,   dem_cell);
	array1D(dem, para.np+4, dem_fnc);
	array1D(yy0.xx, para.np+4, double);	
	array1D(yy0.yy, para.np+4, double);	
	array1D(yy1.xx, para.np+4, double);
	array1D(yy1.yy, para.np+4, double);
	array1D(yy2.xx, para.np+4, double);	
	array1D(yy2.yy, para.np+4, double);	
	array1D(yy3.xx, para.np+4, double);	
	array1D(yy3.yy, para.np+4, double);	
	array1D(vv1.xx, para.np+4, double);
	array1D(vv1.yy, para.np+4, double);
	array1D(vv2.xx, para.np+4, double);
	array1D(vv2.yy, para.np+4, double);
	array1D(vv3.xx, para.np+4, double);
	array1D(vv3.yy, para.np+4, double);	
	array1D(cf1.xx, para.np+4, double);
	array1D(cf1.yy, para.np+4, double);
	array1D(cf2.xx, para.np+4, double);
	array1D(cf2.yy, para.np+4, double);
	array1D(cf3.xx, para.np+4, double);
	array1D(cf3.yy, para.np+4, double);	
	array1D(ff1.xx, para.np+4, double);
	array1D(ff1.yy, para.np+4, double);
	array1D(ff2.xx, para.np+4, double);
	array1D(ff2.yy, para.np+4, double);
	array1D(ff3.xx, para.np+4, double);
	array1D(ff3.yy, para.np+4, double);		
	array1D(th1, para.np+4, double);
	array1D(th2, para.np+4, double);
	array1D(th3, para.np+4, double);
	array1D(og1, para.np+4, double);
	array1D(og2, para.np+4, double);
	array1D(og3, para.np+4, double);
	array1D(cm1, para.np+4, double);
	array1D(cm2, para.np+4, double);
	array1D(cm3, para.np+4, double);
	array1D(fm1, para.np+4, double);
	array1D(fm2, para.np+4, double);
	array1D(fm3, para.np+4, double);	
	array1D(nxt, para.np+4, int);	
	
	
	array1D(cpx.yy, para.count, double);
	array1D(cpx.xx, para.count, double);
	array1D(rnt.yy, para.count, double);
	array1D(rnt.xx, para.count, double);	
	array1D(stp.yy, para.count, double);
	array1D(stp.xx, para.count, double);

	array1D(sf1.xx, para.np+4, double);	
	array1D(sf1.yy, para.np+4, double);	
	array1D(sm1, para.np+4, double);
	array1D(sf2.xx, para.np+4, double);	
	array1D(sf2.yy, para.np+4, double);	
	array1D(sm2, para.np+4, double);
	array1D(sf3.xx, para.np+4, double);	
	array1D(sf3.yy, para.np+4, double);	
	array1D(sm3, para.np+4, double);
	#pragma endregion Array_old_variables_20260514

	#pragma region Array_New_variables_20260514
	array2D(ss.xx, para.ny+4, para.nx+4, double);
	array2D(ss.xy, para.ny+4, para.nx+4, double);
	array2D(ss.yx, para.ny+4, para.nx+4, double);
	array2D(ss.yy, para.ny+4, para.nx+4, double);
	array2D(tau.xx, para.ny+4, para.nx+4, double);
	array2D(tau.xy, para.ny+4, para.nx+4, double);
	array2D(tau.yx, para.ny+4, para.nx+4, double);
	array2D(tau.yy, para.ny+4, para.nx+4, double);
	array2D(afp.xx, para.ny+4, para.nx+4, double);
	array2D(afp.yy, para.ny+4, para.nx+4, double);
	array2D(afv.xx, para.ny+4, para.nx+4, double);
	array2D(afv.yy, para.ny+4, para.nx+4, double);
	array2D(amp, para.ny+4, para.nx+4, double);
	array2D(amv, para.ny+4, para.nx+4, double);
	array1D(pf1.xx, para.np+4, double);	
	array1D(pf1.yy, para.np+4, double);
	array1D(pf2.xx, para.np+4, double);
	array1D(pf2.yy, para.np+4, double);
	array1D(pf3.xx, para.np+4, double);	
	array1D(pf3.yy, para.np+4, double);	
	array1D(vf1.xx, para.np+4, double);	
	array1D(vf1.yy, para.np+4, double);
	array1D(vf2.xx, para.np+4, double);	
	array1D(vf2.yy, para.np+4, double);
	array1D(vf3.xx, para.np+4, double);	
	array1D(vf3.yy, para.np+4, double);
	array1D(pm1, para.np+4, double);
	array1D(pm2, para.np+4, double);
	array1D(pm3, para.np+4, double);
	array1D(vm1, para.np+4, double);
	array1D(vm2, para.np+4, double);
	array1D(vm3, para.np+4, double);


	array2D(ss_ue.xx, para.ny+4, para.nx+4, double);
	array2D(ss_ue.xy, para.ny+4, para.nx+4, double);
	array2D(ss_ue.yx, para.ny+4, para.nx+4, double);
	array2D(ss_ue.yy, para.ny+4, para.nx+4, double);
	array2D(tau_ue.xx, para.ny+4, para.nx+4, double);
	array2D(tau_ue.xy, para.ny+4, para.nx+4, double);
	array2D(tau_ue.yx, para.ny+4, para.nx+4, double);
	array2D(tau_ue.yy, para.ny+4, para.nx+4, double);
	array2D(afp_ue.xx, para.ny+4, para.nx+4, double);
	array2D(afp_ue.yy, para.ny+4, para.nx+4, double);
	array2D(afv_ue.xx, para.ny+4, para.nx+4, double);
	array2D(afv_ue.yy, para.ny+4, para.nx+4, double);
	array2D(amp_ue, para.ny+4, para.nx+4, double);
	array2D(amv_ue, para.ny+4, para.nx+4, double);
	array1D(pf1_ue.xx, para.np+4, double);	
	array1D(pf1_ue.yy, para.np+4, double);
	array1D(pf2_ue.xx, para.np+4, double);
	array1D(pf2_ue.yy, para.np+4, double);
	array1D(pf3_ue.xx, para.np+4, double);	
	array1D(pf3_ue.yy, para.np+4, double);	
	array1D(vf1_ue.xx, para.np+4, double);	
	array1D(vf1_ue.yy, para.np+4, double);
	array1D(vf2_ue.xx, para.np+4, double);	
	array1D(vf2_ue.yy, para.np+4, double);
	array1D(vf3_ue.xx, para.np+4, double);	
	array1D(vf3_ue.yy, para.np+4, double);
	array1D(pm1_ue, para.np+4, double);
	array1D(pm2_ue, para.np+4, double);
	array1D(pm3_ue, para.np+4, double);
	array1D(vm1_ue, para.np+4, double);
	array1D(vm2_ue, para.np+4, double);
	array1D(vm3_ue, para.np+4, double);

	array2D(sse.xx, para.ny+4, para.nx+4, double);
	array2D(sse.xy, para.ny+4, para.nx+4, double);
	array2D(sse.yx, para.ny+4, para.nx+4, double);
	array2D(sse.yy, para.ny+4, para.nx+4, double);
	array2D(tau_sse.xx, para.ny+4, para.nx+4, double);
	array2D(tau_sse.xy, para.ny+4, para.nx+4, double);
	array2D(tau_sse.yx, para.ny+4, para.nx+4, double);
	array2D(tau_sse.yy, para.ny+4, para.nx+4, double);
	array2D(afp_sse.xx, para.ny+4, para.nx+4, double);
	array2D(afp_sse.yy, para.ny+4, para.nx+4, double);
	array2D(afv_sse.xx, para.ny+4, para.nx+4, double);
	array2D(afv_sse.yy, para.ny+4, para.nx+4, double);
	array2D(amp_sse, para.ny+4, para.nx+4, double);
	array2D(amv_sse, para.ny+4, para.nx+4, double);
	array1D(pf1_sse.xx, para.np+4, double);	
	array1D(pf1_sse.yy, para.np+4, double);
	array1D(pf2_sse.xx, para.np+4, double);
	array1D(pf2_sse.yy, para.np+4, double);
	array1D(pf3_sse.xx, para.np+4, double);	
	array1D(pf3_sse.yy, para.np+4, double);	
	array1D(vf1_sse.xx, para.np+4, double);	
	array1D(vf1_sse.yy, para.np+4, double);
	array1D(vf2_sse.xx, para.np+4, double);	
	array1D(vf2_sse.yy, para.np+4, double);
	array1D(vf3_sse.xx, para.np+4, double);	
	array1D(vf3_sse.yy, para.np+4, double);
	array1D(pm1_sse, para.np+4, double);
	array1D(pm2_sse, para.np+4, double);
	array1D(pm3_sse, para.np+4, double);
	array1D(vm1_sse, para.np+4, double);
	array1D(vm2_sse, para.np+4, double);
	array1D(vm3_sse, para.np+4, double);

	array2D(taue.xx, para.ny+4, para.nx+4, double);
	array2D(taue.xy, para.ny+4, para.nx+4, double);
	array2D(taue.yx, para.ny+4, para.nx+4, double);
	array2D(taue.yy, para.ny+4, para.nx+4, double);
	array2D(afp_taue.xx, para.ny+4, para.nx+4, double);
	array2D(afp_taue.yy, para.ny+4, para.nx+4, double);
	array2D(afv_taue.xx, para.ny+4, para.nx+4, double);
	array2D(afv_taue.yy, para.ny+4, para.nx+4, double);
	array2D(amp_taue, para.ny+4, para.nx+4, double);
	array2D(amv_taue, para.ny+4, para.nx+4, double);
	array1D(pf1_taue.xx, para.np+4, double);	
	array1D(pf1_taue.yy, para.np+4, double);
	array1D(pf2_taue.xx, para.np+4, double);
	array1D(pf2_taue.yy, para.np+4, double);
	array1D(pf3_taue.xx, para.np+4, double);	
	array1D(pf3_taue.yy, para.np+4, double);	
	array1D(vf1_taue.xx, para.np+4, double);	
	array1D(vf1_taue.yy, para.np+4, double);
	array1D(vf2_taue.xx, para.np+4, double);	
	array1D(vf2_taue.yy, para.np+4, double);
	array1D(vf3_taue.xx, para.np+4, double);	
	array1D(vf3_taue.yy, para.np+4, double);
	array1D(pm1_taue, para.np+4, double);
	array1D(pm2_taue, para.np+4, double);
	array1D(pm3_taue, para.np+4, double);
	array1D(vm1_taue, para.np+4, double);
	array1D(vm2_taue, para.np+4, double);
	array1D(vm3_taue, para.np+4, double);


	#pragma endregion Array_New_variables_20260514

	array2D(data, para.cT/para.dT/st_num+1, 10000, double);	
	
	SMAC(out, set, data, 
		&uu1, &uu2,  &uu3, &adv,
		ppp, dpp, div, res, phig2, phig3, tmp, 
		&vfxx, &vfyy, pois, &bicg, 
		hev, dlt, lvs0, lvm0, lvm3, 
		phir, phim, phif, phil, phit2, phit3,
		sfd1,  sfd2, sfd3, lvf3, 
		&rnf, &rns, &rnfc, &rnfa, &rnsc, &rnsa, &rnft, &rnfr, &flx, 
		&vvv,  &euu, &sft,
		demc,
		dem,
		&yy0,
		&yy1, &yy2, &yy3,
		&vv1, &vv2, &vv3,
		th1, th2, th3,
		og1, og2, og3, 
		nxt,
		&cf1, &cf2, &cf3, 
		cm1, cm2, cm3,
		&ff1, &ff2, &ff3, 
		fm1, fm2, fm3,
		&cpx, &rnt, &stp, 
		&sf1, &sf2, &sf3, sm1, sm2, sm3,

		&ss, &tau, &afp, &afv,amp, amv,
		&pf1, &pf2, &pf3, &vf1, &vf2, &vf3,
		pm1,  pm2,  pm3,  vm1,  vm2,  vm3,
		&ss_ue, &tau_ue, &afp_ue, &afv_ue,amp_ue, amv_ue,
		&pf1_ue, &pf2_ue, &pf3_ue, &vf1_ue, &vf2_ue, &vf3_ue,
		pm1_ue,  pm2_ue,  pm3_ue,  vm1_ue,  vm2_ue,  vm3_ue,
		&sse, &tau_sse, &afp_sse, &afv_sse,amp_sse, amv_sse,
		&pf1_sse, &pf2_sse, &pf3_sse, &vf1_sse, &vf2_sse, &vf3_sse,
		pm1_sse,  pm2_sse,  pm3_sse,  vm1_sse,  vm2_sse,  vm3_sse,
		&taue, &afp_taue, &afv_taue,amp_taue, amv_taue,
		&pf1_taue, &pf2_taue, &pf3_taue, &vf1_taue, &vf2_taue, &vf3_taue,
		pm1_taue,  pm2_taue,  pm3_taue,  vm1_taue,  vm2_taue,  vm3_taue
		);


		

	#pragma region free_old_variables_20260514
	free1D(hev, hevnum*4+1);
	
	free2D(uu1.xx, para.ny+4, para.nx+4);
	free2D(uu1.yy, para.ny+4, para.nx+4);
	free2D(uu2.xx, para.ny+4, para.nx+4);
	free2D(uu2.yy, para.ny+4, para.nx+4);
	free2D(uu3.xx, para.ny+4, para.nx+4);
	free2D(uu3.yy, para.ny+4, para.nx+4);
	free2D(adv.xx, para.ny+4, para.nx+4);
	free2D(adv.yy, para.ny+4, para.nx+4);
	free2D(vvv.xx, para.ny+4, para.nx+4);
	free2D(vvv.yy, para.ny+4, para.nx+4);
	free2D(euu.xx, para.ny+4, para.nx+4);
	free2D(euu.yy, para.ny+4, para.nx+4);
	free2D(sft.xx, para.ny+4, para.nx+4);
	free2D(sft.yy, para.ny+4, para.nx+4);
	free2D(ppp, para.ny+4, para.nx+4);
	free2D(tmp, para.ny+4, para.nx+4);
	// free2D(dpp, para.ny+4, para.nx+4);
	// free2D(div, para.ny+4, para.nx+4);
	free2D(dlt, para.ny+4, para.nx+4);
	free2D(lvs0, para.ny+4, para.nx+4);
	free2D(lvm0, para.ny+4, para.nx+4);
	free2D(lvm3, para.ny+4, para.nx+4);
	free2D(lvf3, para.ny+4, para.nx+4);
	free2D(sfd1, para.ny+4, para.nx+4);
	free2D(sfd2, para.ny+4, para.nx+4);
	free2D(sfd3, para.ny+4, para.nx+4);
	free2D(rnf.xx, para.ny+4, para.nx+4);
	free2D(rnf.yy, para.ny+4, para.nx+4);
	free2D(rns.xx, para.ny+4, para.nx+4);
	free2D(rns.yy, para.ny+4, para.nx+4);
	free2D(rnfc.xx, para.ny+4, para.nx+4);
	free2D(rnfc.yy, para.ny+4, para.nx+4);
	free2D(rnfa.xx, para.ny+4, para.nx+4);
	free2D(rnfa.yy, para.ny+4, para.nx+4);
	free2D(rnsc.xx, para.ny+4, para.nx+4);
	free2D(rnsc.yy, para.ny+4, para.nx+4);
	free2D(rnsa.xx, para.ny+4, para.nx+4);
	free2D(rnsa.yy, para.ny+4, para.nx+4);

	free2D(rnft.xx, para.ny+4, para.nx+4);
	free2D(rnft.yy, para.ny+4, para.nx+4);
	free2D(rnfr.xx, para.ny+4, para.nx+4);
	free2D(rnfr.yy, para.ny+4, para.nx+4);

	free2D(flx.xx, para.ny+4, para.nx+4);
	free2D(flx.yy, para.ny+4, para.nx+4);
	free2D(phim, para.ny+4, para.nx+4);
	free2D(phir, para.ny+4, para.nx+4);
	free2D(phif, para.ny+4, para.nx+4);
	free2D(phil, para.ny+4, para.nx+4);
	free2D(phit2, para.ny+4, para.nx+4);
	free2D(phit3, para.ny+4, para.nx+4);
	


	// mgbicg new term	
	for(lv=0; lv < para.level; lv++){
		for(jj=0; jj < (para.ny >> lv) + 4; jj++){
			free(pois[lv]. xm[jj]);
			free(pois[lv]. xp[jj]);
			free(pois[lv]. ym[jj]);
			free(pois[lv]. yp[jj]);
			free(pois[lv]. cc[jj]);
			free(pois[lv]. ic[jj]);
			
		}
		free(pois[lv]. xm);
		free(pois[lv]. xp);
		free(pois[lv]. ym);
		free(pois[lv]. yp);
		free(pois[lv]. cc);
		free(pois[lv]. ic);
	}
	free(pois);
	
	free_mg2D(bicg.rr, para.level, para.ny    , para.nx    );
	free_mg2D(bicg.rt, para.level, para.ny    , para.nx    );
	free_mg2D(bicg.ap, para.level, para.ny    , para.nx    );
	free_mg2D(bicg.at, para.level, para.ny    , para.nx    );
	free2D   (bicg.r0,             para.ny + 4, para.nx + 4);
	free2D   (bicg.pp,             para.ny + 4, para.nx + 4);
	free2D   (bicg.ee,             para.ny + 4, para.nx + 4);
	free2D   (bicg.et,             para.ny + 4, para.nx + 4);
	free2D   (bicg.ae,             para.ny + 4, para.nx + 4);
	

	free_mg2D(dpp, para.level, para.ny, para.nx);
	free_mg2D(div, para.level, para.ny, para.nx);
	free_mg2D(res, para.level, para.ny, para.nx);
	free_mg2D(phig2, para.level, para.ny, para.nx);
	free_mg2D(phig3, para.level, para.ny, para.nx);

	// mgbicg new term
	

	free2D(vfxx.xmxm, para.ny+4, para.nx+4);
	free2D(vfxx.xpxp, para.ny+4, para.nx+4);
	free2D(vfxx.ymym, para.ny+4, para.nx+4);
	free2D(vfxx.ypyp, para.ny+4, para.nx+4);
	free2D(vfxx.ymxm, para.ny+4, para.nx+4);
	free2D(vfxx.ypxm, para.ny+4, para.nx+4);
	free2D(vfxx.ymxp, para.ny+4, para.nx+4);
	free2D(vfxx.ypxp, para.ny+4, para.nx+4);
	free2D(vfxx.ccxx, para.ny+4, para.nx+4);
	free2D(vfxx.ccyy, para.ny+4, para.nx+4);
	
	free2D(vfyy.xmxm, para.ny+4, para.nx+4);
	free2D(vfyy.xpxp, para.ny+4, para.nx+4);
	free2D(vfyy.ymym, para.ny+4, para.nx+4);
	free2D(vfyy.ypyp, para.ny+4, para.nx+4);
	free2D(vfyy.ymxm, para.ny+4, para.nx+4);
	free2D(vfyy.ypxm, para.ny+4, para.nx+4);
	free2D(vfyy.ymxp, para.ny+4, para.nx+4);
	free2D(vfyy.ypxp, para.ny+4, para.nx+4);
	free2D(vfyy.ccxx, para.ny+4, para.nx+4);
	free2D(vfyy.ccyy, para.ny+4, para.nx+4);
	
	
	
	free2D(demc, para.cy,   para.cx);
	free1D(dem, para.np+4);	
	free1D(yy0.xx, para.np+4);	
	free1D(yy0.yy, para.np+4);	
	free1D(yy1.xx, para.np+4);
	free1D(yy1.yy, para.np+4);
	free1D(yy2.xx, para.np+4);
	free1D(yy2.yy, para.np+4);
	free1D(yy3.xx, para.np+4);
	free1D(yy3.yy, para.np+4);	
	
	free1D(vv1.xx, para.np+4);
	free1D(vv1.yy, para.np+4);
	free1D(vv2.xx, para.np+4);
	free1D(vv2.yy, para.np+4);
	free1D(vv3.xx, para.np+4);
	free1D(vv3.yy, para.np+4);	
	
	free1D(cf1.xx, para.np+4);
	free1D(cf1.yy, para.np+4);
	free1D(cf2.xx, para.np+4);
	free1D(cf2.yy, para.np+4);
	free1D(cf3.xx, para.np+4);
	free1D(cf3.yy, para.np+4);		
	
	free1D(ff1.xx, para.np+4);
	free1D(ff1.yy, para.np+4);
	free1D(ff2.xx, para.np+4);
	free1D(ff2.yy, para.np+4);
	free1D(ff3.xx, para.np+4);
	free1D(ff3.yy, para.np+4);		
		
	free1D(th1, para.np+4);
	free1D(th2, para.np+4);
	free1D(th3, para.np+4);
	free1D(og1, para.np+4);
	free1D(og2, para.np+4);
	free1D(og3, para.np+4);
	free1D(cm1, para.np+4);
	free1D(cm2, para.np+4);
	free1D(cm3, para.np+4);
	free1D(fm1, para.np+4);
	free1D(fm2, para.np+4);
	free1D(fm3, para.np+4);	
	free1D(nxt, para.np+4);

	free1D(cpx.yy, para.count);
	free1D(cpx.xx, para.count);
	free1D(rnt.yy, para.count);
	free1D(rnt.xx, para.count);	
	free1D(stp.yy, para.count);
	free1D(stp.xx, para.count);
	free1D(sf1.xx, para.np+4);	
	free1D(sf1.yy, para.np+4);	
	free1D(sm1,    para.np+4);
	free1D(sf2.xx, para.np+4);
	free1D(sf2.yy, para.np+4);	
	free1D(sm2,    para.np+4);
	free1D(sf3.xx, para.np+4);	
	free1D(sf3.yy, para.np+4);	
	free1D(sm3,    para.np+4);	

	free1D(sf1.xx, para.np+4);	
	free1D(sf1.yy, para.np+4);
	free1D(sm1, para.np+4);
	free1D(sf2.xx, para.np+4);	
	free1D(sf2.yy, para.np+4);
	free1D(sm2, para.np+4);	
	free1D(sf3.xx, para.np+4);	
	free1D(sf3.yy, para.np+4);
	free1D(sm3, para.np+4);
	#pragma endregion free_old_variables_20260514

	#pragma region free_New_variables_20260514
	free2D(ss.xx, para.ny+4, para.nx+4);
	free2D(ss.xy, para.ny+4, para.nx+4);
	free2D(ss.yx, para.ny+4, para.nx+4);
	free2D(ss.yy, para.ny+4, para.nx+4);
	free2D(tau.xx, para.ny+4, para.nx+4);
	free2D(tau.xy, para.ny+4, para.nx+4);
	free2D(tau.yx, para.ny+4, para.nx+4);
	free2D(tau.yy, para.ny+4, para.nx+4);
	free2D(afp.xx, para.ny+4, para.nx+4);
	free2D(afp.yy, para.ny+4, para.nx+4);
	free2D(afv.xx, para.ny+4, para.nx+4);
	free2D(afv.yy, para.ny+4, para.nx+4);
	free2D(amp, para.ny+4, para.nx+4);
	free2D(amv, para.ny+4, para.nx+4);
	free1D(pf1.xx, para.np+4);	
	free1D(pf1.yy, para.np+4);
	free1D(pf2.xx, para.np+4);	
	free1D(pf2.yy, para.np+4);
	free1D(pf3.xx, para.np+4);	
	free1D(pf3.yy, para.np+4);	
	free1D(vf1.xx, para.np+4);	
	free1D(vf1.yy, para.np+4);
	free1D(vf2.xx, para.np+4);	
	free1D(vf2.yy, para.np+4);
	free1D(vf3.xx, para.np+4);	
	free1D(vf3.yy, para.np+4);
	free1D(pm1, para.np+4);
	free1D(pm2, para.np+4);
	free1D(pm3, para.np+4);
	free1D(vm1, para.np+4);
	free1D(vm2, para.np+4);
	free1D(vm3, para.np+4);

/////////////////////////////////////////
	free2D(ss_ue.xx, para.ny+4, para.nx+4);
	free2D(ss_ue.xy, para.ny+4, para.nx+4);
	free2D(ss_ue.yx, para.ny+4, para.nx+4);
	free2D(ss_ue.yy, para.ny+4, para.nx+4);
	free2D(tau_ue.xx, para.ny+4, para.nx+4);
	free2D(tau_ue.xy, para.ny+4, para.nx+4);
	free2D(tau_ue.yx, para.ny+4, para.nx+4);
	free2D(tau_ue.yy, para.ny+4, para.nx+4);
	free2D(afp_ue.xx, para.ny+4, para.nx+4);
	free2D(afp_ue.yy, para.ny+4, para.nx+4);
	free2D(afv_ue.xx, para.ny+4, para.nx+4);
	free2D(afv_ue.yy, para.ny+4, para.nx+4);
	free2D(amp_ue, para.ny+4, para.nx+4);
	free2D(amv_ue, para.ny+4, para.nx+4);
	free1D(pf1_ue.xx, para.np+4);
	free1D(pf1_ue.yy, para.np+4);
	free1D(pf2_ue.xx, para.np+4);
	free1D(pf2_ue.yy, para.np+4);
	free1D(pf3_ue.xx, para.np+4);
	free1D(pf3_ue.yy, para.np+4);
	free1D(vf1_ue.xx, para.np+4);
	free1D(vf1_ue.yy, para.np+4);
	free1D(vf2_ue.xx, para.np+4);
	free1D(vf2_ue.yy, para.np+4);
	free1D(vf3_ue.xx, para.np+4);
	free1D(vf3_ue.yy, para.np+4);
	free1D(pm1_ue, para.np+4);
	free1D(pm2_ue, para.np+4);
	free1D(pm3_ue, para.np+4);
	free1D(vm1_ue, para.np+4);
	free1D(vm2_ue, para.np+4);
	free1D(vm3_ue, para.np+4);

	free2D(sse.xx, para.ny+4, para.nx+4);
	free2D(sse.xy, para.ny+4, para.nx+4);
	free2D(sse.yx, para.ny+4, para.nx+4);
	free2D(sse.yy, para.ny+4, para.nx+4);
	free2D(tau_sse.xx, para.ny+4, para.nx+4);
	free2D(tau_sse.xy, para.ny+4, para.nx+4);
	free2D(tau_sse.yx, para.ny+4, para.nx+4);
	free2D(tau_sse.yy, para.ny+4, para.nx+4);
	free2D(afp_sse.xx, para.ny+4, para.nx+4);
	free2D(afp_sse.yy, para.ny+4, para.nx+4);
	free2D(afv_sse.xx, para.ny+4, para.nx+4);
	free2D(afv_sse.yy, para.ny+4, para.nx+4);
	free2D(amp_sse, para.ny+4, para.nx+4);
	free2D(amv_sse, para.ny+4, para.nx+4);
	free1D(pf1_sse.xx, para.np+4);
	free1D(pf1_sse.yy, para.np+4);
	free1D(pf2_sse.xx, para.np+4);
	free1D(pf2_sse.yy, para.np+4);
	free1D(pf3_sse.xx, para.np+4);
	free1D(pf3_sse.yy, para.np+4);
	free1D(vf1_sse.xx, para.np+4);
	free1D(vf1_sse.yy, para.np+4);
	free1D(vf2_sse.xx, para.np+4);
	free1D(vf2_sse.yy, para.np+4);
	free1D(vf3_sse.xx, para.np+4);
	free1D(vf3_sse.yy, para.np+4);
	free1D(pm1_sse, para.np+4);
	free1D(pm2_sse, para.np+4);
	free1D(pm3_sse, para.np+4);
	free1D(vm1_sse, para.np+4);
	free1D(vm2_sse, para.np+4);
	free1D(vm3_sse, para.np+4);

	free2D(taue.xx, para.ny+4, para.nx+4);
	free2D(taue.xy, para.ny+4, para.nx+4);
	free2D(taue.yx, para.ny+4, para.nx+4);
	free2D(taue.yy, para.ny+4, para.nx+4);
	free2D(afp_taue.xx, para.ny+4, para.nx+4);
	free2D(afp_taue.yy, para.ny+4, para.nx+4);
	free2D(afv_taue.xx, para.ny+4, para.nx+4);
	free2D(afv_taue.yy, para.ny+4, para.nx+4);
	free2D(amp_taue, para.ny+4, para.nx+4);
	free2D(amv_taue, para.ny+4, para.nx+4);
	free1D(pf1_taue.xx, para.np+4);
	free1D(pf1_taue.yy, para.np+4);
	free1D(pf2_taue.xx, para.np+4);
	free1D(pf2_taue.yy, para.np+4);
	free1D(pf3_taue.xx, para.np+4);
	free1D(pf3_taue.yy, para.np+4);
	free1D(vf1_taue.xx, para.np+4);
	free1D(vf1_taue.yy, para.np+4);
	free1D(vf2_taue.xx, para.np+4);
	free1D(vf2_taue.yy, para.np+4);
	free1D(vf3_taue.xx, para.np+4);
	free1D(vf3_taue.yy, para.np+4);
	free1D(pm1_taue, para.np+4);
	free1D(pm2_taue, para.np+4);
	free1D(pm3_taue, para.np+4);
	free1D(vm1_taue, para.np+4);
	free1D(vm2_taue, para.np+4);
	free1D(vm3_taue, para.np+4);
	#pragma endregion Array_New_variables_20260514

	free2D(data, para.cT/para.dT/st_num+1, 10000);
	
	puts("");
	#ifdef _OPENMP
	time4 = omp_get_wtime();
	printf("  processing time: %f [sec]\n", (double)(time4-time3));
	#else
	time2 = clock();
	printf("  processing time: %f [sec]\n", (double)(time2-time1)/CLOCKS_PER_SEC);
	#endif
	puts("  done !!");
	
	return (0);
}



