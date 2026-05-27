void check_nan_coord(coord *, const char *, int, int *);
void check_nan_coord1(coord1 *, const char *, int, int *);
void check_nan_db_1D(double *, const char *, int, int *);
void check_nan_db_2D(double **, const char *, int, int *);

void check_nan(double val, const char *name, int step, int ii, int jj, int *st_sign) {
    if (isnan(val)) {
        printf("NaN detected: %s at step %d (ii=%d jj=%d)\n",
               name, step, ii, jj);
        fflush(stdout);
		*st_sign =1;
    }else if(fabs(val) > 1.0e12 && *st_sign==0){        
		printf("Over 1.0e12 detected: %s : %.6e, at step %d (ii=%d jj=%d)\n",
               name, val, step, ii, jj);
        fflush(stdout);
		*st_sign =2;
		
	}
	
}

// static inline void check_nan(double val, const char *name, int step, int i, int j) {
    // if (isnan(val)) {
        // printf("NaN detected: %s[%d][%d] at step %d\n", name, i, j, step);
        // fflush(stdout);
    // }
// }

void check_nan_all(
	coord   *uu1, coord   *uu2, coord   *uu3, coord   *adv,
	double **ppp, double **dpp, double **div, double **tmp,
	double **dlt, double **lvr0, double **lvm0, double **lvm3, 
	double **phir, double **phim, 
	double **phif, double **phil, double **phit2, double **phit3,
	double **sfd1, double **sfd2, double **sfd3, double **lvf3,
	coord *rnf, coord *rns, coord *rnfc, coord *rnfa, coord *rnsc, coord *rnsa, coord *flx,
	coord  *vvv, coord  *euu, coord *sft,
	coord1  *yy0,	
	coord1  *yy1, coord1 *yy2, coord1 *yy3,
	coord1  *vv1, coord1 *vv2, coord1 *vv3,
	double  *th1, double *th2, double *th3,
	double  *og1, double *og2, double *og3,
	coord1   *cf1, coord1  *cf2, coord1  *cf3,
	coord1   *ff1, coord1  *ff2, coord1  *ff3,	
	double   *cm1, double  *cm2, double  *cm3,
	double   *fm1, double  *fm2, double  *fm3) 
{	
	int ii, jj, kk;
	int flag=0;
	// printf("check_all\n");
    check_nan_coord(uu1, "uu1", 0, &flag);
    check_nan_coord(uu2, "uu2", 0, &flag);
    check_nan_coord(uu3, "uu3", 0, &flag);
    check_nan_coord(adv, "adv", 0, &flag);
    check_nan_db_2D(ppp,  "ppp",  0, &flag);
    check_nan_db_2D(dpp,  "dpp",  0, &flag);
    check_nan_db_2D(div,  "div",  0, &flag);
    check_nan_db_2D(tmp,  "tmp",  0, &flag);

    check_nan_db_2D(dlt,  "dlt",  0, &flag);
    check_nan_db_2D(lvr0, "lvr0", 0, &flag);
    check_nan_db_2D(lvm0, "lvm0", 0, &flag);
    check_nan_db_2D(lvm3, "lvm3", 0, &flag);
    check_nan_db_2D(phir, "phir", 0, &flag);
    check_nan_db_2D(phim, "phim", 0, &flag);

    check_nan_db_2D(phif, "phif", 0, &flag);
    check_nan_db_2D(phil, "phil", 0, &flag);
    check_nan_db_2D(phit2, "phit2", 0, &flag);
    check_nan_db_2D(phit3, "phit3", 0, &flag);

    check_nan_db_2D(sfd1, "sfd1", 0, &flag);
    check_nan_db_2D(sfd2, "sfd2", 0, &flag);
    check_nan_db_2D(sfd3, "sfd3", 0, &flag);
    check_nan_db_2D(lvf3, "lvf3", 0, &flag);
    check_nan_coord(rnf,  "rnf",  0, &flag);
    check_nan_coord(rns,  "rns",  0, &flag);
    check_nan_coord(rnfc, "rnfc", 0, &flag);
    check_nan_coord(rnfa, "rnfa", 0, &flag);
    check_nan_coord(rnsc, "rnsc", 0, &flag);
    check_nan_coord(rnsa, "rnsa", 0, &flag);
    check_nan_coord(flx,  "flx",  0, &flag);

    check_nan_coord(vvv,  "vvv",  0, &flag);
    check_nan_coord(euu,  "euu",  0, &flag);
    check_nan_coord(sft,  "sft",  0, &flag);

    check_nan_coord1(yy0, "yy0", 0, &flag);
    check_nan_coord1(yy1, "yy1", 0, &flag);
    check_nan_coord1(yy2, "yy2", 0, &flag);
    check_nan_coord1(yy3, "yy3", 0, &flag);

    check_nan_coord1(vv1, "vv1", 0, &flag);
    check_nan_coord1(vv2, "vv2", 0, &flag);
    check_nan_coord1(vv3, "vv3", 0, &flag);
    check_nan_db_1D(th1, "th1", 0, &flag);
    check_nan_db_1D(th2, "th2", 0, &flag);
    check_nan_db_1D(th3, "th3", 0, &flag);

    check_nan_db_1D(og1, "og1", 0, &flag);
    check_nan_db_1D(og2, "og2", 0, &flag);
    check_nan_db_1D(og3, "og3", 0, &flag);

    check_nan_coord1(cf1, "cf1", 0, &flag);
    check_nan_coord1(cf2, "cf2", 0, &flag);
    check_nan_coord1(cf3, "cf3", 0, &flag);

    check_nan_coord1(ff1, "ff1", 0, &flag);
    check_nan_coord1(ff2, "ff2", 0, &flag);
    check_nan_coord1(ff3, "ff3", 0, &flag);

    check_nan_db_1D(cm1, "cm1", 0, &flag);
    check_nan_db_1D(cm2, "cm2", 0, &flag);
    check_nan_db_1D(cm3, "cm3", 0, &flag);

    check_nan_db_1D(fm1, "fm1", 0, &flag);
    check_nan_db_1D(fm2, "fm2", 0, &flag);
    check_nan_db_1D(fm3, "fm3", 0, &flag);

    if (flag == 1) {
        fprintf(stderr, "ERROR: NaN detected. Aborting program.\n");
        exit(EXIT_FAILURE);
    }else if (flag == 2) {
		ii = para.nx/2;
		jj = 3;
		kk = 0;
			
		printf("uu1->xx[%d][%d]: %.6e, uu1->yy[%d][%d]: %.6e\n", ii , jj , uu1->xx[jj][ii], ii, jj, uu1->yy[jj][ii]);
		printf("uu2->xx[%d][%d]: %.6e, uu2->yy[%d][%d]: %.6e\n", ii , jj , uu2->xx[jj][ii], ii, jj, uu2->yy[jj][ii]);
		printf("uu3->xx[%d][%d]: %.6e, uu3->yy[%d][%d]: %.6e\n", ii , jj , uu3->xx[jj][ii], ii, jj, uu3->yy[jj][ii]);
		printf("adv->xx[%d][%d]: %.6e, adv->yy[%d][%d]: %.6e\n", ii , jj , adv->xx[jj][ii], ii, jj, adv->yy[jj][ii]);

		printf("ppp[%d][%d]: %.6e, dpp[%d][%d]: %.6e\n", ii , jj , ppp[jj][ii], ii, jj, dpp[jj][ii]);
		printf("div[%d][%d]: %.6e, tmp[%d][%d]: %.6e\n", ii , jj , div[jj][ii], ii, jj, tmp[jj][ii]);
		printf("dlt[%d][%d]: %.6e, lvr0[%d][%d]: %.6e\n", ii , jj , dlt[jj][ii], ii, jj, lvr0[jj][ii]);
		printf("lvm0[%d][%d]: %.6e, lvm3[%d][%d]: %.6e\n", ii , jj , lvm0[jj][ii], ii, jj, lvm3[jj][ii]);
		printf("phir[%d][%d]: %.6e, phim[%d][%d]: %.6e\n", ii , jj , phir[jj][ii], ii, jj, phim[jj][ii]);

		printf("phif[%d][%d]: %.6e, phil[%d][%d]: %.6e\n", ii , jj , phif[jj][ii], ii, jj, phil[jj][ii]);
		printf("phit2[%d][%d]: %.6e, phit3[%d][%d]: %.6e\n", ii , jj , phit2[jj][ii], ii, jj, phit3[jj][ii]);
		printf("sfd1[%d][%d]: %.6e, sfd2[%d][%d]: %.6e\n", ii , jj , sfd1[jj][ii], ii, jj, sfd2[jj][ii]);
		printf("sfd3[%d][%d]: %.6e, lvf3[%d][%d]: %.6e\n", ii , jj , sfd3[jj][ii], ii, jj, lvf3[jj][ii]);

		printf("vvv->xx[%d][%d]: %.6e, vvv->yy[%d][%d]: %.6e\n", ii , jj , vvv->xx[jj][ii], ii, jj, vvv->yy[jj][ii]);
		printf("euu->xx[%d][%d]: %.6e, euu->yy[%d][%d]: %.6e\n", ii , jj , euu->xx[jj][ii], ii, jj, euu->yy[jj][ii]);
		printf("sft->xx[%d][%d]: %.6e, sft->yy[%d][%d]: %.6e\n", ii , jj , sft->xx[jj][ii], ii, jj, sft->yy[jj][ii]);

		printf("rnf->xx[%d][%d]: %.6e, rnf->yy[%d][%d]: %.6e\n", ii , jj , rnf->xx[jj][ii], ii, jj, rnf->yy[jj][ii]);
		printf("rns->xx[%d][%d]: %.6e, rns->yy[%d][%d]: %.6e\n", ii , jj , rns->xx[jj][ii], ii, jj, rns->yy[jj][ii]);
		printf("rnfc->xx[%d][%d]: %.6e, rnfc->yy[%d][%d]: %.6e\n", ii , jj , rnfc->xx[jj][ii], ii, jj, rnfc->yy[jj][ii]);
		printf("rnfa->xx[%d][%d]: %.6e, rnfa->yy[%d][%d]: %.6e\n", ii , jj , rnfa->xx[jj][ii], ii, jj, rnfa->yy[jj][ii]);
		printf("rnsc->xx[%d][%d]: %.6e, rnsc->yy[%d][%d]: %.6e\n", ii , jj , rnsc->xx[jj][ii], ii, jj, rnsc->yy[jj][ii]);
		printf("rnsa->xx[%d][%d]: %.6e, rnsa->yy[%d][%d]: %.6e\n", ii , jj , rnsa->xx[jj][ii], ii, jj, rnsa->yy[jj][ii]);
		printf("flx->xx[%d][%d]: %.6e, flx->yy[%d][%d]: %.6e\n", ii , jj , flx->xx[jj][ii], ii, jj, flx->yy[jj][ii]);

		printf("yy0->xx[%d]: %.6e, yy0->yy[%d]: %.6e\n", kk, yy0->xx[kk], kk, yy0->yy[kk]);
		printf("yy1->xx[%d]: %.6e, yy1->yy[%d]: %.6e\n", kk, yy1->xx[kk], kk, yy1->yy[kk]);
		printf("yy2->xx[%d]: %.6e, yy2->yy[%d]: %.6e\n", kk, yy2->xx[kk], kk, yy2->yy[kk]);
		printf("yy3->xx[%d]: %.6e, yy3->yy[%d]: %.6e\n", kk, yy3->xx[kk], kk, yy3->yy[kk]);

		printf("vv1->xx[%d]: %.6e, vv1->yy[%d]: %.6e\n", kk, vv1->xx[kk], kk, vv1->yy[kk]);
		printf("vv2->xx[%d]: %.6e, vv2->yy[%d]: %.6e\n", kk, vv2->xx[kk], kk, vv2->yy[kk]);
		printf("vv3->xx[%d]: %.6e, vv3->yy[%d]: %.6e\n", kk, vv3->xx[kk], kk, vv3->yy[kk]);

		printf("cf1->xx[%d]: %.6e, cf1->yy[%d]: %.6e\n", kk, cf1->xx[kk], kk, cf1->yy[kk]);
		printf("cf2->xx[%d]: %.6e, cf2->yy[%d]: %.6e\n", kk, cf2->xx[kk], kk, cf2->yy[kk]);
		printf("cf3->xx[%d]: %.6e, cf3->yy[%d]: %.6e\n", kk, cf3->xx[kk], kk, cf3->yy[kk]);

		printf("ff1->xx[%d]: %.6e, ff1->yy[%d]: %.6e\n", kk, ff1->xx[kk], kk, ff1->yy[kk]);
		printf("ff2->xx[%d]: %.6e, ff2->yy[%d]: %.6e\n", kk, ff2->xx[kk], kk, ff2->yy[kk]);
		printf("ff3->xx[%d]: %.6e, ff3->yy[%d]: %.6e\n", kk, ff3->xx[kk], kk, ff3->yy[kk]);

		printf("th1[%d]: %.6e, th2[%d]: %.6e, th3[%d]: %.6e\n", kk, th1[kk], kk, th2[kk], kk, th3[kk]);
		printf("og1[%d]: %.6e, og2[%d]: %.6e, og3[%d]: %.6e\n", kk, og1[kk], kk, og2[kk], kk, og3[kk]);
		printf("cm1[%d]: %.6e, cm2[%d]: %.6e, cm3[%d]: %.6e\n", kk, cm1[kk], kk, cm2[kk], kk, cm3[kk]);
		printf("fm1[%d]: %.6e, fm2[%d]: %.6e, fm3[%d]: %.6e\n", kk, fm1[kk], kk, fm2[kk], kk, fm3[kk]);
	}
	
}


void check_nan_coord(coord *uu3, const char *name, int step, int *flag) {
    int ii, jj;
	int st_sign=0;
	int nx_2, ny_2;
	ii=para.nx/2;
	jj=para.ny/2;
    // for (ii = 0; ii < para.nx+4; ii++) {
	// for (jj = 0; jj < para.ny+4; jj++) {
		check_nan(uu3->xx[jj  ][ii  ], name, step, ii, jj, &st_sign);
		check_nan(uu3->yy[jj  ][ii  ], name, step, ii, jj, &st_sign);
		// CHECK_NAN(uu3->xx[jj  ][ii  ], step, ii, jj, &flag);
		// CHECK_NAN(uu3->yy[jj  ][ii  ], step, ii, jj, &flag);
		if (st_sign == 1) {
			*flag = 1;   // ここが重要
			// break;       // jjループを抜ける
		} else if(st_sign == 2){
			*flag = 2;
			// break;
		}
	// }
	// if (st_sign == 1) break;
	// if (st_sign == 2) break;	
    // }
}
void check_nan_coord1(coord1 *yy3, const char *name, int step, int *flag) {
	int kk;
	int st_sign=0;
    for (kk = 0; kk < para.np; kk++) {
        check_nan(yy3->xx[kk], name, step, kk, -1, &st_sign);
		check_nan(yy3->yy[kk], name, step, kk, -1, &st_sign);
		
        // CHECK_NAN(yy3->xx[kk], step, kk, -1, &flag);
		// CHECK_NAN(yy3->yy[kk], step, kk, -1, &flag);
		if (st_sign == 1) {
			*flag = 1;   // ここが重要
			break;       // jjループを抜ける
		} else if(st_sign == 2){
			*flag = 2;
			break;
		}
    }
}
void check_nan_db_1D(double *th3, const char *name, int step, int *flag) {
	int kk;
	int st_sign=0;
    for (kk = 0; kk < para.np; kk++) {
		check_nan(th3[kk], name, step, kk, -1, &st_sign);
				
        // CHECK_NAN(th3[kk], step, kk, -1, &flag);
		if (st_sign == 1) {
			*flag = 1;   // ここが重要
			break;       // jjループを抜ける
		} else if(st_sign == 2){
			*flag = 2;
			break;
		}
    }
}
void check_nan_db_2D(double **ppp, const char *name, int step, int *flag) {
	int ii, jj;
	int st_sign=0;
    // for (ii = 0; ii < para.nx+4; ii++) {
	// for (jj = 0; jj < para.ny+4; jj++) {
	ii=para.nx/2;
	jj=para.ny/2;
		check_nan(ppp[jj][ii], name,step, ii, jj, &st_sign);
		
		// CHECK_NAN(ppp[ii][jj], step, ii, jj, &flag);
		if (st_sign == 1) {
			*flag = 1;   // ここが重要
			// break;       // jjループを抜ける
		} else if(st_sign == 2){
			*flag = 2;
			// break;
		}
	// }
	// if (st_sign == 1) break;
	// if (st_sign == 2) break;
	// }
}
