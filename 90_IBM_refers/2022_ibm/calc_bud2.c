double calc_bud2(coord **uu)
{
	int ii, jj;	
	double ans=0.0;
	
	double dudx, dudy;
	double dvdx, dvdy;
	
	double ss11, ss12;
	double ss21, ss22;
	
	double dis;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii, dudx, dudy, dvdx, dvdy, ss11, ss12, ss21, ss22) \
	reduction(+:ans)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		
		dis = 0.0;
		
		// uu
		// dudx + dvdy
		dudx = -uu[jj  ][ii-1].xx
			   +uu[jj  ][ii  ].xx;
			   
		dvdy = -uu[jj-1][ii  ].yy
			   +uu[jj  ][ii  ].yy;
		
		dudx *= para.idx;
		dvdy *= para.idy;
		
		ss11 = dudx;
		ss22 = dvdy;
		
		dis += +0.5*ss11*ss11
			   +0.5*ss22*ss22;
		
		// dudy + dvdx
		// 1/4
		dudy = -uu[jj-1][ii-1].xx
			   +uu[jj  ][ii-1].xx;
			   
		dvdx = -uu[jj-1][ii-1].yy
			   +uu[jj-1][ii  ].yy;
		
		dudy *= para.idy;
		dvdx *= para.idx;	   
			   
		ss12 = 0.5*dudy+0.5*dvdx;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		dis += +0.125*ss12*ss12
			   +0.125*ss21*ss21;
		
		// 2/4
		dudy = -uu[jj-1][ii  ].xx
			   +uu[jj  ][ii  ].xx;
			   
		dvdx = -uu[jj-1][ii  ].yy
			   +uu[jj-1][ii+1].yy;
		
		dudy *= para.idy;
		dvdx *= para.idx;	   
			   
		ss12 = 0.5*dudy+0.5*dvdx;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		dis += +0.125*ss12*ss12
			   +0.125*ss21*ss21;
		
		// 3/4
		dudy = -uu[jj  ][ii-1].xx
			   +uu[jj+1][ii-1].xx;
			   
		dvdx = -uu[jj  ][ii-1].yy
			   +uu[jj  ][ii  ].yy;
		
		dudy *= para.idy;
		dvdx *= para.idx;	   
			   
		ss12 = 0.5*dudy+0.5*dvdx;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		dis += +0.125*ss12*ss12
			   +0.125*ss21*ss21;
		
		// 4/4
		dudy = -uu[jj  ][ii  ].xx
			   +uu[jj+1][ii  ].xx;
			   
		dvdx = -uu[jj  ][ii  ].yy
			   +uu[jj  ][ii+1].yy;
		
		dudy *= para.idy;
		dvdx *= para.idx;	   
			   
		ss12 = 0.5*dudy+0.5*dvdx;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		dis += +0.125*ss12*ss12
			   +0.125*ss21*ss21;
			   
		
		ans += -dis*2.0*para.mu*para.dx*para.dy;
		
	}
	}

	ans /= para.lx*para.ly;
	
	return(ans);

}

