void calc_vvv(coord *vvv, coord1 *yy3, coord1 *vv3, double *omg)
{
	int ii, jj;
	int ex, ey;
	int kk;
	double tx, ty;
	double disx, disy;
	
	ex = para.nx+4;
	ey = para.ny+4;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk, tx, ty, disx, disy) \
	shared(ex, ey, para, vvv, yy3, vv3, omg)
	#endif
	for(kk=0; kk<para.np; kk++){
		for(jj=0; jj<ey; jj++){
		for(ii=0; ii<ex; ii++){

			// nowall_alpha_stationary=0
			tx = ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0);
			ty = ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0);
			disx = ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0) - yy3->xx[kk];
			disy = ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0) - yy3->yy[kk]; 
			if(fabs(tx) < 0.5 * para.lx * para.nx /(double)(para.nx-0)&& fabs(ty) < 0.5 * para.ly * para.ny /(double)(para.ny-0)){
				vvv->xx[jj][ii] = -disy * omg[kk]  +  vv3->xx[kk];
				vvv->yy[jj][ii] =  disx * omg[kk]  +  vv3->yy[kk];
			}
			else{
				vvv->xx[jj][ii] = 0.0;
				vvv->yy[jj][ii] = 0.0;
			}
		}
		}
	}
}

