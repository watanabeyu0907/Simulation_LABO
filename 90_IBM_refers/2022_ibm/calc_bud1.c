double calc_bud1(coord **uu2, coord **uu3)
{
	int ii, jj;	
	double tmp=0.0;
	double ans=0.0;
	coord vel2, vel3;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii, vel2, vel3, tmp) \
	reduction(+:ans)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		
		tmp = 0.0;
		
		vel2.xx = uu2[jj  ][ii-1].xx;
		vel3.xx = uu3[jj  ][ii-1].xx;
				  
		vel2.yy = uu2[jj-1][ii  ].yy;
		vel3.yy = uu3[jj-1][ii  ].yy;
		
		tmp +=+0.5*vel3.xx*vel3.xx
			  +0.5*vel3.yy*vel3.yy
			  -0.5*vel2.xx*vel2.xx
			  -0.5*vel2.yy*vel2.yy;
		
		vel2.xx = uu2[jj  ][ii  ].xx;
		vel3.xx = uu3[jj  ][ii  ].xx;
				  
		vel2.yy = uu2[jj  ][ii  ].yy;
		vel3.yy = uu3[jj  ][ii  ].yy;
		
		tmp +=+0.5*vel3.xx*vel3.xx
			  +0.5*vel3.yy*vel3.yy
			  -0.5*vel2.xx*vel2.xx
			  -0.5*vel2.yy*vel2.yy;
		
		tmp *= 0.5*para.ro*para.idT*para.dx*para.dy;
		ans += tmp;
	}
	}
	
	ans /= para.lx*para.ly;
	
	return(ans);

}

