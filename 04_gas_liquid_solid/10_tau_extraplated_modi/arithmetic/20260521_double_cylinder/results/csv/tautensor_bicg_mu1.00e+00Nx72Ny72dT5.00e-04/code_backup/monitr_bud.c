#define BUD_BASE 17
#define BUD_NCOL 39

extern double calc_bud1(coord *, coord *, double **, double **, double **, double **);
extern double calc_bud2(coord *, double **, double **, double **);
extern double calc_bud3(coord *);
extern void   calc_bud4(coord *, coord *, double **, double **, double **, double **, double *);
extern double calc_bud5(coord *, double **, double **, double **);
extern double calc_bud6(coord *, double **, double **, double **, coord *);
extern double calc_bud7(coord *, double **, double **, double **, double **);
		   
void monitr_bud(int tt, double **data,
				coord  *uu2, coord *uu3, double **ppp,
				double **phir, double **phim, double **phit2, double **phit3,
				double **dlt, double **lvs, coord *vvv, coord *euu, coord *surf, double tht,
				coord1 *yy3, coord1 *vv3, coord1 *ff3, coord1 *pf3, coord1 *vf3, coord1 *cf3, double *th3, double *og3, double *fm3, double *pm3, double *vm3,  double *cm3,  coord1 *cpx, coord1 *rnt, coord1 *stp, coord1 *sf3, double *sm3,
				coord1 *pf3_ue, coord1 *vf3_ue, double *pm3_ue, double *vm3_ue,
				coord1 *pf3_sse, coord1 *vf3_sse, double *pm3_sse, double *vm3_sse,
				coord1 *pf3_taue, coord1 *vf3_taue, double *pm3_taue, double *vm3_taue)
{
	int kk,count;
	double tmp[6];
	
	data[tt][2] = calc_bud1(uu2, uu3, phir, phim, phit2, phit3);
	data[tt][3] =+calc_bud2(uu2, phir, phim, phit2)
				 +calc_bud2(uu3, phir, phim, phit3);
	data[tt][4] =+calc_bud3(uu2)
				 +calc_bud3(uu3);
				  calc_bud4(vvv, euu, ppp, phit3, dlt, lvs, tmp);
	data[tt][5] = tmp[0] + tmp[3];
	data[tt][6] = calc_bud5(uu3, phir, phim, phit3);
	data[tt][7] = calc_bud6(uu3, phir, phim, phit3, surf);
	data[tt][8] = calc_bud7(uu3, ppp, phir, phim, phit3);
				  
	data[tt][ 9] = tmp[1];
	data[tt][10] = tmp[2];
	data[tt][11] = tmp[4];
	data[tt][12] = tmp[5];
	data[tt][13] = tmp[0];
	data[tt][14] = tmp[3];
	
	for(kk=0; kk<para.np; kk++){

		data[tt][BUD_BASE + BUD_NCOL*kk +  0] = yy3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  1] = yy3->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  2] = vv3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  3] = vv3->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  4] = th3[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  5] = og3[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk +  6] = ff3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  7] = ff3->yy[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk +  8] = pf3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk +  9] = pf3->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 10] = vf3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 11] = vf3->yy[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk + 12] = cf3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 13] = cf3->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 14] = sf3->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 15] = sf3->yy[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk + 16] = fm3[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 17] = pm3[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 18] = vm3[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 19] = cm3[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 20] = sm3[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk + 21] = pf3_ue->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 22] = pf3_ue->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 23] = vf3_ue->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 24] = vf3_ue->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 25] = pm3_ue[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 26] = vm3_ue[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk + 27] = pf3_sse->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 28] = pf3_sse->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 29] = vf3_sse->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 30] = vf3_sse->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 31] = pm3_sse[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 32] = vm3_sse[kk];

		data[tt][BUD_BASE + BUD_NCOL*kk + 33] = pf3_taue->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 34] = pf3_taue->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 35] = vf3_taue->xx[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 36] = vf3_taue->yy[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 37] = pm3_taue[kk];
		data[tt][BUD_BASE + BUD_NCOL*kk + 38] = vm3_taue[kk];

	}
	for(count=0; count<para.count; count++){

		data[tt][BUD_BASE + BUD_NCOL*para.np + 6*count + 0] = cpx->xx[count];
		data[tt][BUD_BASE + BUD_NCOL*para.np + 6*count + 1] = cpx->yy[count];

		data[tt][BUD_BASE + BUD_NCOL*para.np + 6*count + 2] = rnt->xx[count];
		data[tt][BUD_BASE + BUD_NCOL*para.np + 6*count + 3] = rnt->yy[count];

		data[tt][BUD_BASE + BUD_NCOL*para.np + 6*count + 4] = stp->xx[count];
		data[tt][BUD_BASE + BUD_NCOL*para.np + 6*count + 5] = stp->yy[count];
	
	}
}

