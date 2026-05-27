void boundary_bicg(bicg_fnc **bicg)
{
	int ii, jj;
	int para_ny_0 = para.ny  ;
	int para_ny_1 = para.ny+1;
	int para_ny_2 = para.ny+2;
	int para_ny_3 = para.ny+3;
	int para_nx_0 = para.nx  ; 
	int para_nx_1 = para.nx+1;
	int para_nx_2 = para.nx+2;
	int para_nx_3 = para.nx+3;


	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(jj) \
	shared(para_nx_0, para_nx_1, para_nx_2, para_nx_3, para_ny_2, bicg)
	#endif
	for(jj=2; jj<para_ny_2; jj++){
		
		bicg[jj][0].r0 = bicg[jj][3].r0;
		bicg[jj][0].rr = bicg[jj][3].rr;
		bicg[jj][0].pp = bicg[jj][3].pp;
		bicg[jj][0].ee = bicg[jj][3].ee;
		bicg[jj][0].ap = bicg[jj][3].ap;
		bicg[jj][0].ae = bicg[jj][3].ae;
		
		bicg[jj][1].r0 = bicg[jj][2].r0;
		bicg[jj][1].rr = bicg[jj][2].rr;
		bicg[jj][1].pp = bicg[jj][2].pp;
		bicg[jj][1].ee = bicg[jj][2].ee;
		bicg[jj][1].ap = bicg[jj][2].ap;
		bicg[jj][1].ae = bicg[jj][2].ae;
		
		bicg[jj][para_nx_2].r0 = bicg[jj][para_nx_1].r0;
		bicg[jj][para_nx_2].rr = bicg[jj][para_nx_1].rr;
		bicg[jj][para_nx_2].pp = bicg[jj][para_nx_1].pp;
		bicg[jj][para_nx_2].ee = bicg[jj][para_nx_1].ee;
		bicg[jj][para_nx_2].ap = bicg[jj][para_nx_1].ap;
		bicg[jj][para_nx_2].ae = bicg[jj][para_nx_1].ae;
		
		bicg[jj][para_nx_3].r0 = bicg[jj][para_nx_0].r0;
		bicg[jj][para_nx_3].rr = bicg[jj][para_nx_0].rr;
		bicg[jj][para_nx_3].pp = bicg[jj][para_nx_0].pp;
		bicg[jj][para_nx_3].ee = bicg[jj][para_nx_0].ee;
		bicg[jj][para_nx_3].ap = bicg[jj][para_nx_0].ap;
		bicg[jj][para_nx_3].ae = bicg[jj][para_nx_0].ae;
		
	}
	
	
	// B.B. @ y direction
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii) \
	shared(para_nx_2, para_ny_0, para_ny_1, para_ny_2, para_ny_3, bicg)
	#endif
	for(ii=2; ii<para_nx_2; ii++){
		
		bicg[0][ii].r0 = bicg[3][ii].r0;
		bicg[0][ii].rr = bicg[3][ii].rr;
		bicg[0][ii].pp = bicg[3][ii].pp;
		bicg[0][ii].ee = bicg[3][ii].ee;
		bicg[0][ii].ap = bicg[3][ii].ap;
		bicg[0][ii].ae = bicg[3][ii].ae;
		
		bicg[1][ii].r0 = bicg[2][ii].r0;
		bicg[1][ii].rr = bicg[2][ii].rr;
		bicg[1][ii].pp = bicg[2][ii].pp;
		bicg[1][ii].ee = bicg[2][ii].ee;
		bicg[1][ii].ap = bicg[2][ii].ap;
		bicg[1][ii].ae = bicg[2][ii].ae;
		
		bicg[para_ny_2][ii].r0 = bicg[para_ny_1][ii].r0;
		bicg[para_ny_2][ii].rr = bicg[para_ny_1][ii].rr;
		bicg[para_ny_2][ii].pp = bicg[para_ny_1][ii].pp;
		bicg[para_ny_2][ii].ee = bicg[para_ny_1][ii].ee;
		bicg[para_ny_2][ii].ap = bicg[para_ny_1][ii].ap;
		bicg[para_ny_2][ii].ae = bicg[para_ny_1][ii].ae;
		
		bicg[para_ny_3][ii].r0 = bicg[para_ny_0][ii].r0;
		bicg[para_ny_3][ii].rr = bicg[para_ny_0][ii].rr;
		bicg[para_ny_3][ii].pp = bicg[para_ny_0][ii].pp;
		bicg[para_ny_3][ii].ee = bicg[para_ny_0][ii].ee;
		bicg[para_ny_3][ii].ap = bicg[para_ny_0][ii].ap;
		bicg[para_ny_3][ii].ae = bicg[para_ny_0][ii].ae;
		
	}
	
}

