double calc_div_rms(double **div)
{
	int ii, jj;
	double sum=0.0;
	double ans;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for private(ii) reduction(+:sum)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		
		sum+=div[jj][ii]*div[jj][ii];
		
	}
	}
	
	ans = sqrt(sum/(double)(para.nx*para.ny));
	
	return(ans);
}

