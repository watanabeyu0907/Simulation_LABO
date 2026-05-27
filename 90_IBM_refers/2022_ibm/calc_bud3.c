double calc_bud3(coord **uu)
{
	int ii, jj;	
	double tmp=0.0;
	double ans=0.0;
	
	double dudx, dudy;
	double dvdx, dvdy;
	
	double ss11, ss12;
	double ss21, ss22;
	double velx, vely;
	

	// boundary @ left
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(dudx, dudy, dvdx, dvdy, ss11, ss12, ss21, ss22, velx, vely) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
		
		// dudy + dvdx
		// 1/2
		vely = +uu[jj-1][    1].yy
			   +uu[jj-1][    2].yy;
		vely*= 0.5;		
		dudy = -uu[jj-1][    1].xx
			   +uu[jj  ][    1].xx;
		dvdx = -uu[jj-1][    1].yy
			   +uu[jj-1][    2].yy;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		tmp += -0.5*ss21*vely*para.dy;
		
		// 2/2
		vely = +uu[jj  ][    1].yy
			   +uu[jj  ][    2].yy;
		vely*= 0.5;		
		dudy = -uu[jj  ][    1].xx
			   +uu[jj+1][    1].xx;
		dvdx = -uu[jj  ][    1].yy
			   +uu[jj  ][    2].yy;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		tmp += -0.5*ss21*vely*para.dy;
		
		
		// dvdy
		velx = +uu[jj  ][    1].yy;
		dudx = -uu[jj  ][    0].xx
			   +uu[jj-1][    2].xx;
		dudx *= para.idx*0.5;
		ss11 = dudx;
		
		tmp += -ss11*vely*para.dy;
	}
	
	// boundary @ right
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(dudx, dudy, dvdx, dvdy, ss11, ss12, ss21, ss22, velx, vely) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
		
		// dudy + dvdx
		// 1/2
		vely = +uu[jj-1][para.nx+1].yy
			   +uu[jj-1][para.nx+2].yy;
		vely*= 0.5;		
		dudy = -uu[jj-1][para.nx+1].xx
			   +uu[jj  ][para.nx+1].xx;
		dvdx = -uu[jj-1][para.nx+1].yy
			   +uu[jj-1][para.nx+2].yy;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		tmp += +0.5*ss21*vely*para.dy;
		
		// 2/2
		vely = +uu[jj  ][para.nx+1].yy
			   +uu[jj  ][para.nx+2].yy;
		vely*= 0.5;		
		dudy = -uu[jj  ][para.nx+1].xx
			   +uu[jj+1][para.nx+1].xx;
		dvdx = -uu[jj  ][para.nx+1].yy
			   +uu[jj  ][para.nx+2].yy;
		ss21 = 0.5*dudy+0.5*dvdx;
		
		tmp += +0.5*ss21*vely*para.dy;
		
		
		// dvdy
		velx = +uu[jj  ][para.nx+1].yy;
		dudx = -uu[jj  ][para.nx  ].xx
			   +uu[jj  ][para.nx+2].xx;
		dudx *= para.idx*0.5;
		ss11 = dudx;
		
		tmp += +ss11*vely*para.dy;
	}

	// boundary @ low
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(dudx, dudy, dvdx, dvdy, ss11, ss12, ss21, ss22, velx, vely) \
	reduction(+:tmp)
	#endif
	for(ii=2; ii<para.nx+2; ii++){
		
		// dudy + dvdx
		// 1/2
		velx = +uu[   1][ii-1].xx
			   +uu[   2][ii-1].xx;
		velx*= 0.5;		
		dudy = -uu[   1][ii-1].xx
			   +uu[   2][ii-1].xx;
		dvdx = -uu[   1][ii-1].yy
			   +uu[   1][ii  ].yy;
		dudy *= para.idy;
		dvdx *= para.idx;
		ss12 = 0.5*dudy+0.5*dvdx;
		
		tmp += -0.5*ss12*velx*para.dx;
		
		// 2/2
		velx = +uu[   1][ii  ].xx
			   +uu[   2][ii  ].xx;
		velx*= 0.5;		
		dudy = -uu[   1][ii  ].xx
			   +uu[   2][ii  ].xx;
		dvdx = -uu[   1][ii  ].yy
			   +uu[   1][ii+1].yy;
		dudy *= para.idy;
		dvdx *= para.idx;
		ss12 = 0.5*dudy+0.5*dvdx;
		
		tmp += -0.5*ss12*velx*para.dx;
		
		
		// dvdy
		vely = +uu[   1][ii  ].yy;
		dvdy = -uu[   0][ii  ].yy
			   +uu[   2][ii  ].yy;
		dvdy *= para.idy*0.5;
		ss22 = dvdy;
		
		tmp += -ss22*vely*para.dx;
	}
	
	// boundary @ top
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(dudx, dudy, dvdx, dvdy, ss11, ss12, ss21, ss22, velx, vely) \
	reduction(+:tmp)
	#endif
	for(ii=2; ii<para.nx+2; ii++){
		
		// dudy + dvdx
		// 1/2
		velx = +uu[para.ny+1][ii-1].xx
			   +uu[para.ny+2][ii-1].xx;
		velx*= 0.5;
		dudy = -uu[para.ny+1][ii-1].xx
			   +uu[para.ny+2][ii-1].xx;
		dvdx = -uu[para.ny+1][ii-1].yy
			   +uu[para.ny+1][ii  ].yy;
		dudy *= para.idy;
		dvdx *= para.idx;
		ss12 = 0.5*dudy+0.5*dvdx;
		
		tmp += +0.5*ss12*velx*para.dx;
		
		// 2/2
		velx = +uu[para.ny+1][ii  ].xx
			   +uu[para.ny+2][ii  ].xx;
		velx*= 0.5;
		dudy = -uu[para.ny+1][ii  ].xx
			   +uu[para.ny+2][ii  ].xx;
		dvdx = -uu[para.ny+1][ii  ].yy
			   +uu[para.ny+1][ii+1].yy;
		dudy *= para.idy;
		dvdx *= para.idx;
		ss12 = 0.5*dudy+0.5*dvdx;
		
		tmp += +0.5*ss12*velx*para.dx;
		
		
		// dvdy
		vely = +uu[para.ny+1][ii  ].yy;
		dvdy = -uu[para.ny  ][ii  ].yy
			   +uu[para.ny+2][ii  ].yy;
		dvdy *= para.idy*0.5;
		ss22 = dvdy;
		
		tmp += +ss22*vely*para.dx;
	}

	ans = tmp*para.mu/(para.lx*para.ly);
	
	return(ans);

}

