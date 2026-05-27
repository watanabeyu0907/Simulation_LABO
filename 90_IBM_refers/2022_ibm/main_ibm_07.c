// --------------------------------------------------
// 
// SMAC simulation
// 
// 2021/02/01 Tomoaki Watamura @ Osaka UNIV.
//
// --------------------------------------------------

# include "watasys.h"
# include "const.c"
# include "myrand.c"

// input
# include "read_set.c"

// // output
# include "write_data.c"
# include "write_core.c"
# include "write_stat.c"
// # include "c_write_st_1.cu"
// # include "c_write_st_2.cu"
# include "monitr_aaa.c"
# include "monitr_div.c"
# include "monitr_bud.c"
// # include "c_monitr_st1.cu"
// # include "c_monitr_st2.cu"

// // smac core
# include "SMAC.c"

# include "memmove_coord.c"
# include "mk_smooth.c"

# include "calc_NSeq.c"
# include "calc_NSeq1_xx.c"
# include "calc_NSeq1_yy.c"
# include "calc_NSeq2_xx.c"
# include "calc_NSeq2_yy.c"

# include "calc_soldp.c"
# include "calc_soldp_sor.c"
# include "calc_soldp_bicg.c"
# include "calc_dp_adj.c"
# include "calc_div.c"
# include "calc_div_rms.c"
# include "correct_up.c"
# include "correct_uv.c"

# include "initial_uu.c"
# include "initial_pp.c"
# include "initial_vv.c"
# include "initial_yy.c"
# include "initial_aa.c"
# include "initial_ta.c"
# include "initial_dia.c"
// # include "initial_fm.c"
# include "initial_fs.c"

# include "boundary_ta.c"
# include "boundary_uu.c"
# include "boundary_pp.c"
# include "boundary_bicg.c"

// calc energy budget
# include "calc_bud1.c"
# include "calc_bud2.c"
# include "calc_bud3.c"
# include "calc_bud4.c"

// # include "ptcl_frc.c"
# include "ptcl_frc_01.c"
# include "ptcl_frc_02.c"
# include "ptcl_frc_03.c"
# include "ptcl_frc_04.c"
# include "ptcl_col.c"
# include "ptcl_vel.c"
# include "ptcl_pos.c"
# include "ptcl_lst.c"

int main(int argc, char *argv[])
{
	char out[256]="test2d.csv";
	char set[256]="set_cavity.csv";
	char ch, *tch;

	int count=0;
	
	// Eulerian
	coord  **uu1, **uu2, **uu3; // at cell surface
	coord  **adv;
	double **ppp, **dpp, **div; // at cell centre
	double **aaa, ***taa, ***saa;
	coord  **aax, ***tax, ***sax;
	coord  **vx2, **vx3;
	
	pois_fnc **pois;
	bicg_fnc **bicg;
	dem_cell **demc;
	
	// Lagrangian
	dem_fnc *dem;
	coord   *yy1, *yy2, *yy3;
	coord   *vv1, *vv2, *vv3;
	coord   *cf1, *cf2, *cf3;
	coord   *ff1, *ff2, *ff3;
	double  *th1, *th2, *th3;
	double  *og1, *og2, *og3;
	double  *cm1, *cm2, *cm3;
	double  *fm1, *fm2, *fm3;
	int     *nxt;
	
	double **smooth;
	double **data;
	// double **d_xt, **d_ty;

	
	time_t time1, time2;
	time1=clock();


	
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
	
	
	printf("  lx = %8.3f\n",para.lx);
	printf("  ly = %8.3f\n",para.ly);
	printf("  lz = %8.3f\n",para.lz);
	printf("  wu = %8.3f\n",para.wu);
	printf("  nu = %8.3f\n",para.mu/para.ro);
	printf("  Re = %8.2e\n",para.Re);
	printf("  Cr = %8.2f\n",para.Cr);
	printf("  Ep = %8.2e\n",para.Ep);
	printf("  nx = %8d\n",para.nx);
	printf("  ny = %8d\n",para.ny);
	printf("  nz = %8d\n",para.nz);
	printf("  dx = %5.2e\n",para.dx);
	printf("  dy = %5.2e\n",para.dy);
	printf("  dz = %5.2e\n",para.dz);
	printf("  dt = %5.2e\n",para.dT);
	printf("  ct = %8.3f\n",para.cT);
	puts("");
	printf("  np = %8d\n",para.np);
	printf("  Dp = %5.2e\n",para.Dp);
	printf("  Ds = %5.2e\n",para.Ds);
	printf("  bt = %8.3f\n",para.bt);
	printf("  init ptcl pos x: %3.2f - %3.2f\n",para.x0,para.x1);
	printf("  init ptcl pos y: %3.2f - %3.2f\n",para.y0,para.y1);
	printf("  init ptcl pos z: %3.2f - %3.2f\n",para.z0,para.z1);
	printf("  sg = %8.3f\n",para.sg);
	printf("  kn = %5.2e\n",para.kn);
	printf("  kt = %5.2e\n",para.kt);
	printf("  en = %5.2e\n",para.en);
	printf("  et = %5.2e\n",para.et);
	puts("");
	printf("  cx = %8d\n",para.cx);
	printf("  cy = %8d\n",para.cy);
	printf("  cz = %8d\n",para.cz);
	printf(" icx = %5.2e\n",para.icx);
	printf(" icy = %5.2e\n",para.icy);
	printf(" icz = %5.2e\n",para.icz);
	puts("");
	
	
	
	// making array
	array2D(uu1, para.ny+4, para.nx+4, coord);
	array2D(uu2, para.ny+4, para.nx+4, coord);
	array2D(uu3, para.ny+4, para.nx+4, coord);
	array2D(adv, para.ny+4, para.nx+4, coord);
	array2D(ppp, para.ny+4, para.nx+4, double);
	array2D(dpp, para.ny+4, para.nx+4, double);
	array2D(div, para.ny+4, para.nx+4, double);
	array2D(aaa, para.ny+4, para.nx+4, double);
	array3D(taa, para.np, para.ny+4, para.nx+4, double);
	array3D(saa, para.np, para.ny+4, para.nx+4, double);
	array2D(aax, para.ny+4, para.nx+4, coord);
	array3D(tax, para.np, para.ny+4, para.nx+4, coord);
	array3D(sax, para.np, para.ny+4, para.nx+4, coord);
	array2D(vx2, para.ny+4, para.nx+4, coord);
	array2D(vx3, para.ny+4, para.nx+4, coord);
	array2D(smooth, 5, 5, double);
	
	array2D(pois, para.ny+4, para.nx+4, pois_fnc);
	array2D(bicg, para.ny+4, para.nx+4, bicg_fnc);
	array2D(demc, para.cy,   para.cx,   dem_cell);
	
	array1D(dem, para.np+4, dem_fnc);
	array1D(yy1, para.np+4, coord);
	array1D(yy2, para.np+4, coord);
	array1D(yy3, para.np+4, coord);
	array1D(vv1, para.np+4, coord);
	array1D(vv2, para.np+4, coord);
	array1D(vv3, para.np+4, coord);
	array1D(cf1, para.np+4, coord);
	array1D(cf2, para.np+4, coord);
	array1D(cf3, para.np+4, coord);
	array1D(ff1, para.np+4, coord);
	array1D(ff2, para.np+4, coord);
	array1D(ff3, para.np+4, coord);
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
	
	array2D(data, para.cT/para.dT/st_num+1, 20, double);
	// array2D(d_xt, para.cT/para.dT/st_num+1, para.nx+1, double);
	// array2D(d_ty, para.ny+1, para.cT/para.dT/st_num+1, double);
	
	// // SMAC method
	SMAC(out, data, 
		uu1,  uu2,  uu3, adv,
		ppp,  dpp,  div,
		pois, bicg, demc,
		dem, 
		yy1, yy2, yy3,
		vv1, vv2, vv3,
		th1, th2, th3,
		og1, og2, og3, 
		nxt, smooth,
		aaa, aax, taa, tax, saa, sax,
		vx2, vx3, 
		cf1, cf2, cf3, 
		cm1, cm2, cm3,
		ff1, ff2, ff3, 
		fm1, fm2, fm3);
	
	free2D(uu1, para.ny+4, para.nx+4);
	free2D(uu2, para.ny+4, para.nx+4);
	free2D(uu3, para.ny+4, para.nx+4);
	free2D(adv, para.ny+4, para.nx+4);
	free2D(ppp, para.ny+4, para.nx+4);
	free2D(dpp, para.ny+4, para.nx+4);
	free2D(div, para.ny+4, para.nx+4);
	free2D(aaa, para.ny+4, para.nx+4);
	free3D(taa, para.np, para.ny+4, para.nx+4);
	free3D(saa, para.np, para.ny+4, para.nx+4);
	free2D(aax, para.ny+4, para.nx+4);
	free3D(tax, para.np, para.ny+4, para.nx+4);
	free3D(sax, para.np, para.ny+4, para.nx+4);
	free2D(vx2, para.ny+4, para.nx+4);
	free2D(vx3, para.ny+4, para.nx+4);
	free2D(smooth, 5, 5);
	
	free2D(pois, para.ny+4, para.nx+4);
	free2D(bicg, para.ny+4, para.nx+4);
	free2D(demc, para.cy,   para.cx  );
	
	free1D(dem, para.np+4);
	free1D(yy1, para.np+4);
	free1D(yy2, para.np+4);
	free1D(yy3, para.np+4);
	free1D(vv1, para.np+4);
	free1D(vv2, para.np+4);
	free1D(vv3, para.np+4);
	free1D(cf1, para.np+4);
	free1D(cf2, para.np+4);
	free1D(cf3, para.np+4);
	free1D(ff1, para.np+4);
	free1D(ff2, para.np+4);
	free1D(ff3, para.np+4);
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
	
	time2=clock();
	puts("");
	printf("  processing time: %f [sec]\n", (double)(time2-time1)/CLOCKS_PER_SEC);
	puts("  done !!");
	free2D(data, para.cT/para.dT/st_num+1, 20);
	// free2D(d_xt, para.cT/para.dT/st_num+1, para.nx+1);
	// free2D(d_ty, para.ny+1, para.cT/para.dT/st_num+1);

	
	
	return (0);
}



