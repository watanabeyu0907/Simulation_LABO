void ptcl_pos(
	coord  *yy2, coord  *yy3, 
	coord  *vv2, coord  *vv3, 
	double *th2, double *th3,
	double *og2, double *og3)
{	
	int kk;
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	shared(para, yy2, yy3, vv2, vv3, th2, th3, og2, og3)
	#endif
	for(kk=0; kk<para.np; kk++){
		
		yy3[kk].xx = yy2[kk].xx + (0.5*vv3[kk].xx+0.5*vv2[kk].xx)*para.dT;
		yy3[kk].yy = yy2[kk].yy + (0.5*vv3[kk].yy+0.5*vv2[kk].yy)*para.dT;
		th3[kk]    = th2[kk]    + (0.5*og3[kk]   +0.5*og2[kk]   )*para.dT;
		
	}
	
}

