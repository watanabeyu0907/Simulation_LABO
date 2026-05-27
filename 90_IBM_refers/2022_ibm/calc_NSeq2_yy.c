void calc_NSeq2_yy(coord **uu2, coord **uu3, coord **adv, int rem, double *sum)
{
	int ii, jj;
	int para_ny_1 = para.ny+1;
	int para_nx_2 = para.nx+2;
	int sx_rem_2;
	int sy_rem_2;
	int sx[8] = {0, 1, 1, 0};
	int sy[8] = {0, 1, 0, 1};

	double vis2, vis3;
	double nu ,rst;
	
	double epsi;
	double tmp = 0.0;
	
	sx_rem_2 = sx[rem]+2;
	sy_rem_2 = sy[rem]+2;
	
	
	// ( 1-b ) y vel	
	#ifdef _OPENMP
	#pragma omp parallel for simd\
	default(none) \
	private(ii, jj) \
	private(epsi, nu, vis2, vis3, rst) \
	shared(para, para_nx_2, para_ny_1, sy_rem_2, sx_rem_2) \
	shared(uu2, uu3, adv) \
	reduction(+: tmp)
	#endif
	for(jj=sy_rem_2; jj<para_ny_1; jj+=2)
	for(ii=sx_rem_2; ii<para_nx_2; ii+=2){
		
		epsi = uu3[jj][ii].yy;
		if(epsi==0.0) epsi=1.0;		  
		
		nu = para.mu/para.ro;
		
		vis2 = +1.0*(para.idx*para.idx)*uu2[jj  ][ii-1].yy
			   -2.0*(para.idx*para.idx)*uu2[jj  ][ii  ].yy
			   +1.0*(para.idx*para.idx)*uu2[jj  ][ii+1].yy
			   
			   +1.0*(para.idy*para.idy)*uu2[jj-1][ii  ].yy*2.0
			   -2.0*(para.idy*para.idy)*uu2[jj  ][ii  ].yy*2.0
			   +1.0*(para.idy*para.idy)*uu2[jj+1][ii  ].yy*2.0
			   
			   +1.0*(para.idx*para.idy)*uu2[jj  ][ii-1].xx
			   -1.0*(para.idx*para.idy)*uu2[jj+1][ii-1].xx
			   -1.0*(para.idx*para.idy)*uu2[jj  ][ii  ].xx
			   +1.0*(para.idx*para.idy)*uu2[jj+1][ii  ].xx
			   ;
		
		vis3 = +1.0*(para.idx*para.idx)*uu3[jj  ][ii-1].yy
			   +1.0*(para.idx*para.idx)*uu3[jj  ][ii+1].yy
			   
			   +1.0*(para.idy*para.idy)*uu3[jj-1][ii  ].yy*2.0
			   +1.0*(para.idy*para.idy)*uu3[jj+1][ii  ].yy*2.0
			   
			   +1.0*(para.idx*para.idy)*uu3[jj  ][ii-1].xx
			   -1.0*(para.idx*para.idy)*uu3[jj+1][ii-1].xx
			   -1.0*(para.idx*para.idy)*uu3[jj  ][ii  ].xx
			   +1.0*(para.idx*para.idy)*uu3[jj+1][ii  ].xx
			   ;
				
		rst =  -2.0*(para.idx*para.idx)
			   -2.0*(para.idy*para.idy)*2.0;
		
		
		// y vel
		uu3[jj][ii].yy
			=(uu2[jj][ii].yy
			 +para.dT*(
				+adv[jj][ii].yy
				+0.5*nu*vis2
				+0.5*nu*vis3
			 )
			)
			/(
				+1.0
				-0.5*nu*rst*para.dT
			);			
			
		epsi = 1.0 - uu3[jj][ii].yy/epsi;
		
		tmp+=epsi*epsi;
	}
	
	*sum = tmp;

}

