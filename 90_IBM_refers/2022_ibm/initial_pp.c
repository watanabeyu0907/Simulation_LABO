void initial_pp(double **pp)
{
	int ii, jj;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii)
	#endif
	for(jj=0; jj<para.ny+4; jj++){
	for(ii=0; ii<para.nx+4; ii++){
		pp[jj][ii] = 0.0;
	}
	}
	
}

