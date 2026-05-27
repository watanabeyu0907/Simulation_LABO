void calc_dp_adj(double **dp)
{
	int ii, jj;
	double sum=0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for private(ii) reduction(+:sum)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		
		sum+=dp[jj][ii];
		
	}
	}
	
	sum/=(double)(para.nx*para.ny);
	
	#ifdef _OPENMP
	#pragma omp parallel for private(ii)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		
		dp[jj][ii] -= sum;
		
	}
	}


}

