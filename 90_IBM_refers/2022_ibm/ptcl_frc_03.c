extern void initial_uu(coord **);
extern void initial_aa(double **, coord **);

void ptcl_frc_03(
	coord   *yyy, coord  *vvv, double *omg, 
	double **aaa, coord **aax, 
	double ***saa, coord ***sax, 
	coord **vvx, coord **uu3)
{	
	// double pi = 4.0*atan(1.0);
	
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	int kk;
	
	double rr_ti, rr_tj, rr, rd;
	double vx, vy, fx, fy;
	
	
	initial_uu(vvx);
	initial_aa(aaa, aax);
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj, kk) \
	shared(para, para_nx_2, para_ny_2, saa, aaa)
	#endif
	for(jj = 2; jj < para_ny_2; jj++)
	for(ii = 2; ii < para_nx_2; ii++)
	for(kk = 0; kk < para.np; kk++)	
		aaa[jj][ii] += saa[kk][jj][ii];
		
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj, kk) \
	private(vx, vy, fx, fy) \
	private(rr_ti, rr_tj, rr, rd) \
	shared(para, para_nx_2, para_ny_2) \
	shared(yyy, sax, vvv, omg, uu3, aax, vvx)
	#endif
	for(jj = 2; jj < para_ny_2; jj++)
	for(ii = 2; ii < para_nx_2; ii++){
		for(kk=0; kk<para.np; kk++){
			
			rr_ti = ((double)ii - 1.0)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
			fx    = vx - uu3[jj][ii].xx;
			
			aax[jj][ii].xx += sax[kk][jj][ii].xx;
			vvx[jj][ii].xx += sax[kk][jj][ii].xx*fx;
			
			
			rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.0)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
			fy    = vy - uu3[jj][ii].yy;
			
			aax[jj][ii].yy += sax[kk][jj][ii].yy;
			vvx[jj][ii].yy += sax[kk][jj][ii].yy*fy;
			
		}
		
	}
	
}

