void ptcl_vel(
	dem_fnc *dem, 
	coord1 *vv1, coord1 *vv2, coord1 *vv3, 
	double *og1, double *og2, double *og3, 
	coord1 *cf1, coord1 *cf2, coord1 *cf3, 
	double *cm1, double *cm2, double *cm3, 
	coord1 *ff1, coord1 *ff2, coord1 *ff3, 
	double *fm1, double *fm2, double *fm3,
	coord1 *sf3, double *sm3,
	double *sum)
{	
	int kk;
	// double mom;
	double vol, mas, omg;
	double masp, momp;	
	coord0 axl;
	
	double eps1, eps2, eps3;
	double tmp = 0.0;
	double sg = para.rop/para.ro1;
	// double pi   = 4.0*atan(1.0);
	double grav = -para.gg;
	double beta = 2.0*pi*para.bt/360.0;
	// double beta = 0.0;
	// double cv   = 0.0;
	
	
	#ifdef _OPENMP
	#pragma  omp parallel for \
	default(none) \
	private(kk, vol, mas, axl, omg) \
	private(masp, momp) \
	private(eps1, eps2, eps3) \
	shared(para, pi, dem, grav, beta, sg) \
	shared(vv1 ,vv2, vv3, og1, og2, og3) \
	shared(cf1, cf2, cf3, cm1, cm2, cm3) \
	shared(ff1, ff2, ff3, fm1, fm2, fm3) \
	shared(sf3, sm3) \
	reduction(+: tmp)
	#endif
	for(kk=0; kk<para.np; kk++){
		
		eps1 = vv3->xx[kk];
		eps2 = vv3->yy[kk];
		eps3 = og3[kk];
		
		vol = 0.25*pi*pow(dem[kk].dd, 2.0);
		// vol  = pow(dem[kk].dd, 2.0);


		mas  = vol*para.ro1;
		masp = vol*para.rop;
		
		// mom = 0.5*mas*0.25*pow(dem[kk].dd, 2.0);
		momp = 0.5*masp*0.25*pow(dem[kk].dd, 2.0);
		
		
		// axl.xx = + grav*sin(beta);
		// axl.yy = + grav*cos(beta);
		// omg=0.0;

		axl.xx = + grav*sin(beta)
				 + (0.5*cf3->xx[kk]+0.5*cf2->xx[kk]-0.0*cf1->xx[kk])/masp
				 + (0.5*ff3->xx[kk]+0.5*ff2->xx[kk]-0.0*ff1->xx[kk])/masp
				 + (sf3->xx[kk])/masp;
		
		axl.yy = + grav*cos(beta)
				 + (0.5*cf3->yy[kk]+0.5*cf2->yy[kk]-0.0*cf1->yy[kk])/masp
				 + (0.5*ff3->yy[kk]+0.5*ff2->yy[kk]-0.0*ff1->yy[kk])/masp
				 + (sf3->yy[kk])/masp;
		
		omg = + (0.5*cm3[kk]+0.5*cm2[kk]+0.0*cm1[kk])/momp
			  + (0.5*fm3[kk]+0.5*fm2[kk]+0.0*fm1[kk])/momp
			  + (sm3[kk])/momp;
			  
		// printf("  grav_sin: %3.6f,  grav_cos: %3.6f         \n", grav*sin(beta),grav*cos(beta));
		// printf("  gravity_term_y: %3.6f, fluid_term_y: %3.6f\n", grav*cos(beta), (0.5*ff3->yy[kk]+0.5*ff2->yy[kk]-0.0*ff1->yy[kk])/masp);
		// printf("  sg: %3.6f,  masp: %3.6f, momp: %3.6f     \n", sg, masp, momp);
		// printf("  ax1 xx: %3.6f,  ax1 yy: %3.6f, omg: %3.6f \n", axl.xx,     axl.yy,     omg   );
		// printf("  ff1 xx: %3.6f,  ff1 yy: %3.6f, fm1: %3.6f \n", ff1->xx[0], ff1->yy[0], fm1[0]);
		// printf("  ff2 xx: %3.6f,  ff2 yy: %3.6f, fm2: %3.6f \n", ff2->xx[0], ff2->yy[0], fm2[0]);
		// printf("  ff3 xx: %3.6f,  ff3 yy: %3.6f, fm3: %3.6f \n", ff3->xx[0], ff3->yy[0], fm3[0]);

		// axl.xx = + grav*sin(beta)*(sg-1.0)   /(sg+cv)
				 // + (0.5*cf3->xx[kk]+0.5*cf2->xx[kk]-0.0*cf1->xx[kk])/(sg+cv)/mas
				 // + (0.5*ff3->xx[kk]+0.5*ff2->xx[kk]-0.0*ff1->xx[kk])/(sg+cv)/mas
				 // + cv*(vv3->xx[kk]-vv1->xx[kk])     /(sg+cv)*para.idT*0.5;
		
		// axl.yy = + grav*cos(beta)*(sg-1.0)   /(sg+cv)
				 // + (0.5*cf3->yy[kk]+0.5*cf2->yy[kk]-0.0*cf1->yy[kk])/(sg+cv)/mas
				 // + (0.5*ff3->yy[kk]+0.5*ff2->yy[kk]-0.0*ff1->yy[kk])/(sg+cv)/mas
				 // + cv*(vv3->yy[kk]-vv1->yy[kk])     /(sg+cv)*para.idT*0.5;
		
		// omg = + (0.5*cm3[kk]+0.5*cm2[kk]+0.0*cm1[kk])/(sg+cv)/mom
			  // + (0.5*fm3[kk]+0.5*fm2[kk]+0.0*fm1[kk])/(sg+cv)/mom
			  // +  cv*(og3[kk]-og1[kk])    /(sg+cv)*para.idT*0.5;
			  

		
		// axl.xx = + grav*sin(beta)*(sg-1.0)   /(sg+cv)
				 // + cf3->xx[kk]/(sg+cv)/mas
				 // + ff3->xx[kk]/(sg+cv)/mas;
		
		// axl.yy = + grav*cos(beta)*(sg-1.0)   /(sg+cv)
				 // + cf3->yy[kk]/(sg+cv)/mas
				 // + ff3->yy[kk]/(sg+cv)/mas;
		
		// omg = + cm3[kk]/(sg+cv)/mom
			  // + fm3[kk]/(sg+cv)/mom;
		
		vv3->xx[kk] = vv2->xx[kk] + axl.xx*para.dT;
		vv3->yy[kk] = vv2->yy[kk] + axl.yy*para.dT;
		// og3[kk]    = og2[kk]    + omg   *para.dT;

		// vv3->xx[kk] = 0.0;
		// vv3->yy[kk] = 0.0;
		og3[kk]    = 0.0;

		
		eps1 = 1.0 - (vv3->xx[kk]+1.0e-99)/(eps1+1.0e-99);
		eps2 = 1.0 - (vv3->yy[kk]+1.0e-99)/(eps2+1.0e-99);
		eps3 = 1.0 - (og3[kk]   +1.0e-99)/(eps3+1.0e-99);
		
		// tmp += pow(eps1,2.0) + pow(eps2,2.0) + pow(eps3,2.0);
		tmp += pow(eps1,2.0) + pow(eps2,2.0);

		if (cf3->xx[kk]>1.0e3){
			printf("  vv2 xx: %3.6f,  vv2 yy: %3.6f, og2: %3.6f \n", vv2->xx[0], vv2->yy[0], og2[0]);
			printf("  ff2 xx: %3.6f,  ff2 yy: %3.6f, fm2: %3.6f \n", ff2->xx[0], ff2->yy[0], fm2[0]);
			printf("  cf2 xx: %3.6f,  cf2 yy: %3.6f, cm2: %3.6f \n\n", cf2->xx[0], cf2->yy[0], cm2[0]);	
			
			printf("  vv3 xx: %3.6f,  vv3 yy: %3.6f, og3: %3.6f \n", vv3->xx[0], vv3->yy[0], og3[0]);
			printf("  ff3 xx: %3.6f,  ff3 yy: %3.6f, fm3: %3.6f \n", ff3->xx[0], ff3->yy[0], fm3[0]);
			printf("  cf3 xx: %3.6f,  cf3 yy: %3.6f, cm3: %3.6f \n\n", cf3->xx[0], cf3->yy[0], cm3[0]);	
		}			
		

	}
	
	*sum = tmp;
	
}

