double calc_bud4(coord **uu2, coord **uu3, coord **vx2, coord **vx3)
{
	int ii, jj;	
	double tmp=0.0;
	double ans=0.0;
	coord ff1, ff2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii, ff1, ff2, tmp) \
	reduction(+:ans)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		
		ff1.xx =+vx2[jj  ][ii-1].xx*uu2[jj  ][ii-1].xx
				+vx3[jj  ][ii-1].xx*uu3[jj  ][ii-1].xx;
		ff1.yy =+vx2[jj-1][ii  ].yy*uu2[jj-1][ii  ].yy
				+vx3[jj-1][ii  ].yy*uu3[jj-1][ii  ].yy;
		
		ff2.xx =+vx2[jj  ][ii  ].xx*uu2[jj  ][ii  ].xx
				+vx3[jj  ][ii  ].xx*uu3[jj  ][ii  ].xx;
		ff2.yy =+vx2[jj  ][ii  ].yy*uu2[jj  ][ii  ].yy
				+vx3[jj  ][ii  ].yy*uu3[jj  ][ii  ].yy;
		
		tmp = +0.25*ff1.xx
			  +0.25*ff1.yy
			  +0.25*ff2.xx
			  +0.25*ff2.yy;
			   
		
		tmp *= para.ro*para.idT*para.dx*para.dy;
		ans += tmp;
	}
	}
	
	ans /= para.lx*para.ly;
	
	return(ans);

}

