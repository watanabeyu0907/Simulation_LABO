void init_vv3(coord1 *vv)
{
	int kk;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(kk) \
	shared(para,vv)	
	#endif
	for(kk=0; kk<para.np; kk++){
		vv->xx[kk] =  0.0;
		vv->yy[kk] =  -0.13;
	}
	for(kk=para.np; kk<para.np+4; kk++){
		vv->xx[kk] = 0.0;
		vv->yy[kk] = 0.0;
	}
	
	
}
