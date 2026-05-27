void initial_vv(coord *vv)
{
	int kk;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for 
	#endif
	for(kk=0; kk<para.np+4; kk++){
		vv[kk].xx = 0.0;
		vv[kk].yy = 0.0;
	}
	
}