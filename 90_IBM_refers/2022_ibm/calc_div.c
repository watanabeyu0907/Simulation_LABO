void calc_div(coord **uu, double **div)
{
	int ii, jj;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){

		// calculation of divergence
		div[jj][ii] = +(-uu[jj  ][ii-1].xx
				        +uu[jj  ][ii  ].xx)*para.idx
				      +(-uu[jj-1][ii  ].yy
				        +uu[jj  ][ii  ].yy)*para.idy;
		
		div[jj][ii] *= para.idT; 
					 
	}
	}

}

