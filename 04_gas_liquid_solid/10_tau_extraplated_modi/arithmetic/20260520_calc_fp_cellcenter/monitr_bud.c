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
				double **dlt, double **lvs, 
				coord *vvv, coord *euu, coord *surf, 
				double tht,
				coord1 *yy3, coord1 *vv3, coord1 *ff3, coord1 *pf3, coord1 *vf3, coord1 *cf3, double *th3, double *og3, double *fm3, double *pm3, double *vm3,   double *cm3,   coord1 *cpx, coord1 *rnt, coord1 *stp, coord1 *sf3, double *sm3)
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

		data[tt][17+21*kk] = yy3->xx[kk];
		data[tt][18+21*kk] = yy3->yy[kk];
		data[tt][19+21*kk] = vv3->xx[kk];
		data[tt][20+21*kk] = vv3->yy[kk];
		data[tt][21+21*kk] = th3[kk];
		data[tt][22+21*kk] = og3[kk];		
		data[tt][23+21*kk] = ff3->xx[kk];
		data[tt][24+21*kk] = ff3->yy[kk];
		data[tt][25+21*kk] = pf3->xx[kk];
		data[tt][26+21*kk] = pf3->yy[kk];
		data[tt][27+21*kk] = vf3->xx[kk];
		data[tt][28+21*kk] = vf3->yy[kk];
		data[tt][29+21*kk] = cf3->xx[kk];
		data[tt][30+21*kk] = cf3->yy[kk];
		data[tt][31+21*kk] = fm3[kk];
		data[tt][32+21*kk] = pm3[kk];
		data[tt][33+21*kk] = vm3[kk];
		data[tt][34+21*kk] = cm3[kk];
		data[tt][35+21*kk] = sf3->xx[kk];
		data[tt][36+21*kk] = sf3->yy[kk];
		data[tt][37+21*kk] = sm3[kk];
	}
	for(count=0; count<para.count; count++){

		data[tt][17+21*para.np+6*count] = cpx->xx[count];
		data[tt][18+21*para.np+6*count] = cpx->yy[count];

		data[tt][19+21*para.np+6*count] = rnt->xx[count];
		data[tt][20+21*para.np+6*count] = rnt->yy[count];

		data[tt][21+21*para.np+6*count] = stp->xx[count];
		data[tt][22+21*para.np+6*count] = stp->yy[count];
	
	}
}

