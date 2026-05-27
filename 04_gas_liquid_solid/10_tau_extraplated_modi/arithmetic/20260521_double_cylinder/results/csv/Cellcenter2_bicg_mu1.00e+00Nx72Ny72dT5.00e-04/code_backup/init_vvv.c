void init_vvv(coord *vvv)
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
	shared(ex, ey, para, vvv)
	#endif
	for(kk=0; kk<para.np; kk++){
		for(jj=0; jj<ey; jj++){
		for(ii=0; ii<ex; ii++){

			// nowall_alpha_stationary=0
			tx = ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-8);
			ty = ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-8);
			disx = ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-8) - 0.0;
			disy = ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-8) - 0.0; 
			if(sqrt(tx*tx+ty*ty) < para.lx*0.5*para.nx/(double)(para.nx-8)){
				vvv->xx[jj][ii] = -disy * para.og;
				vvv->yy[jj][ii] =  disx * para.og;
			}
			else{
				vvv->xx[jj][ii] = 0.0;
				vvv->yy[jj][ii] = 0.0;
			}
		}
		}
	}
}

