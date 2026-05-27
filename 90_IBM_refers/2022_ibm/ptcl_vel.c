void ptcl_vel(
	dem_fnc *dem, 
	coord  *vv1, coord  *vv2, coord  *vv3, 
	double *og1, double *og2, double *og3, 
	coord  *cf1, coord  *cf2, coord  *cf3, 
	double *cm1, double *cm2, double *cm3, 
	coord  *ff1, coord  *ff2, coord  *ff3, 
	double *fm1, double *fm2, double *fm3, 
	double *sum)
{	
	int kk;
	double vol, mas, mom, omg;
	coord axl;
	
	double eps1, eps2, eps3;
	double tmp = 0.0;
	// double pi   = 4.0*atan(1.0);
	double grav =-9.8;
	double beta = 2.0*pi*para.bt/360.0;
	double cv   = 1.0;
	
	
	#ifdef _OPENMP
	#pragma  omp parallel for \
	default(none) \
	private(kk, vol, mas, mom, axl, omg) \
	private(eps1, eps2, eps3) \
	shared(para, pi, dem, grav, beta, cv) \
	shared(vv1 ,vv2, vv3, og1, og2, og3) \
	shared(cf1, cf2, cf3, cm1, cm2, cm3) \
	shared(ff1, ff2, ff3, fm1, fm2, fm3) \
	reduction(+: tmp)
	#endif
	for(kk=0; kk<para.np; kk++){
		
		eps1 = vv3[kk].xx;
		eps2 = vv3[kk].yy;
		eps3 = og3[kk];
		
		vol = 0.25*pi*pow(dem[kk].dd, 2.0);
		mas = vol*para.ro;
		mom = 0.5*mas*0.25*pow(dem[kk].dd, 2.0);
		
		
		axl.xx = + grav*sin(beta)*(para.sg-1.0)   /(para.sg+cv)
				 + (0.5*cf3[kk].xx+0.5*cf2[kk].xx-0.0*cf1[kk].xx)/(para.sg+cv)/mas
				 + (0.5*ff3[kk].xx+0.5*ff2[kk].xx-0.0*ff1[kk].xx)/(para.sg+cv)/mas
				 + cv*(vv3[kk].xx-vv1[kk].xx)     /(para.sg+cv)*para.idT*0.5;
		
		axl.yy = + grav*cos(beta)*(para.sg-1.0)   /(para.sg+cv)
				 + (0.5*cf3[kk].yy+0.5*cf2[kk].yy-0.0*cf1[kk].yy)/(para.sg+cv)/mas
				 + (0.5*ff3[kk].yy+0.5*ff2[kk].yy-0.0*ff1[kk].yy)/(para.sg+cv)/mas
				 + cv*(vv3[kk].yy-vv1[kk].yy)     /(para.sg+cv)*para.idT*0.5;
		
		omg = + (0.5*cm3[kk]+0.5*cm2[kk]+0.0*cm1[kk])/(para.sg+cv)/mom
			  + (0.5*fm3[kk]+0.5*fm2[kk]+0.0*fm1[kk])/(para.sg+cv)/mom
			  +  cv*(og3[kk]-og1[kk])    /(para.sg+cv)*para.idT*0.5;
		
		vv3[kk].xx = vv2[kk].xx + axl.xx*para.dT;
		vv3[kk].yy = vv2[kk].yy + axl.yy*para.dT;
		og3[kk]    = og2[kk]    + omg   *para.dT;
		
		eps1 = 1.0 - (vv3[kk].xx+1.0e-99)/(eps1+1.0e-99);
		eps2 = 1.0 - (vv3[kk].yy+1.0e-99)/(eps2+1.0e-99);
		eps3 = 1.0 - (og3[kk]   +1.0e-99)/(eps3+1.0e-99);
		
		tmp += pow(eps1,2.0) + pow(eps2,2.0) + pow(eps3,2.0);
	}
	
	*sum = tmp;
	
}

