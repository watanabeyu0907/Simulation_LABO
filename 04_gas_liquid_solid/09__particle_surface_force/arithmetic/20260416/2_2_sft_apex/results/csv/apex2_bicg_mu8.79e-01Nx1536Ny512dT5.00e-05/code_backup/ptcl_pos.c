void ptcl_pos(
	coord1 *yy2, coord1 *yy3, 
	coord1 *vv2, coord1 *vv3, 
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
		
		yy3->xx[kk] = yy2->xx[kk] + (0.5*vv3->xx[kk]+0.5*vv2->xx[kk])*para.dT;
		yy3->yy[kk] = yy2->yy[kk] + (0.5*vv3->yy[kk]+0.5*vv2->yy[kk])*para.dT;
		th3[kk]    = th2[kk]    + (0.5*og3[kk]   +0.5*og2[kk]   )*para.dT;

		// yy3->xx[kk] = yy2->xx[kk] + vv3->xx[kk]*para.dT;
		// yy3->yy[kk] = yy2->yy[kk] + vv3->yy[kk]*para.dT;
		// th3[kk]    = th2[kk]    + og3[kk]   *para.dT;
		
	}
	// printf("yy3_xx:%3.9f, yy3_yy:%3.9f \n\n",yy3[0].xx,yy3[0].yy);

}

