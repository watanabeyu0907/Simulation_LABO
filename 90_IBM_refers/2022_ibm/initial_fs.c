void initial_fs(coord *fsf, double *fsm)
{
	int kk;
	int para_np_4 = para.np+4;
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(kk) \
	shared(para_np_4, fsf)
	#endif
	for(kk=0; kk<para_np_4; kk++){
		
		fsf[kk].xx = 0.0;
		
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(kk) \
	shared(para_np_4, fsf)
	#endif
	for(kk=0; kk<para_np_4; kk++){
		
		fsf[kk].yy = 0.0;
		
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(kk) \
	shared(para_np_4, fsm)
	#endif
	for(kk=0; kk<para_np_4; kk++){
		
		fsm[kk]    = 0.0;
		
	}
	
}
