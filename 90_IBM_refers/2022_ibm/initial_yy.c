void initial_yy(dem_fnc *dem, coord *yyy)
{
	int ii, jj;
	int kk, ll;
	
	int numx;
	double aa;
	double rand1, rand2;
	
	double dis;
	int err;
	
	rand1 = 0.0;
	rand2 = 0.0;
	
	
	for(kk=0; kk<para.np; kk++){
		if(para.np==1){
			yyy[kk].xx = 0.5*para.lx;
			yyy[kk].yy = 0.6*para.ly;
			// yyy[kk].xx = 1.6*dem[kk].dd;
			// yyy[kk].yy = para.ly-0.55*dem[kk].dd;
		}
		else{
			aa = sqrt((para.x1-para.x0)*(para.lx-para.Dp)
					 *(para.y1-para.y0)*(para.ly-para.Dp)
					  /para.np*2.0/3.0/sqrt(3.0));
			
			numx = (para.x1-para.x0)*para.lx/(sqrt(3.0)*aa);
			
			ii = (int)(kk%numx);
			jj = (int)(kk/numx+0.5);
			
			yyy[kk].xx = + 0.5*para.Dp
						 + para.lx*para.x0
						 + sqrt(3.0)*aa*((double)ii+0.25)
						 + (double)(jj%2)*sqrt(3.0)/2.0*aa
						 + 0.2*aa*(2.0*myrand()-1.0);
							
			yyy[kk].yy = + 0.5*para.Dp
						 + para.ly*para.y0
						 + 3.0/2.0*aa*((double)jj+0.25)
						 + 0.2*sqrt(3.0)/2.0*aa*(2.0*myrand()-1.0);
			
		}
	}
	
	for(kk=0; kk<para.np; kk++){	
		if(para.np==1);
		else{
			if(yyy[kk].xx <         + 0.5*dem[kk].dd + 2.5*para.dx
			|| yyy[kk].xx > para.lx - 0.5*dem[kk].dd - 2.5*para.dx
			|| yyy[kk].yy <         + 0.5*dem[kk].dd + 2.5*para.dx
			|| yyy[kk].yy > para.ly - 0.5*dem[kk].dd - 2.5*para.dx){
				
				err = 1;
				while(err==1){
					
					yyy[kk].xx = myrand()*(para.x1-para.x0)*(para.lx-dem[kk].dd-5.0*para.dx)+0.5*dem[kk].dd+2.5*para.dx + para.lx*para.x0;
					yyy[kk].yy = myrand()*(para.y1-para.y0)*(para.ly-dem[kk].dd-5.0*para.dx)+0.5*dem[kk].dd+2.5*para.dx + para.ly*para.y0;
					
					err = 0;
					for(ll=0; ll<para.np; ll++){
						if(ll!=kk){
							dis = sqrt(pow(yyy[kk].xx-yyy[ll].xx, 2.0) + pow(yyy[kk].yy-yyy[ll].yy, 2.0));
							if(dis < 0.5*(dem[kk].dd+dem[ll].dd) + 5.0*para.dx){
								err = 1;
								break;							
							}
						}
					}
					
				}
			}
		}
	}
	
	if(para.sg < 1.0){
		for(kk=0; kk<para.np; kk++){	
			yyy[kk].xx =              + para.lx*para.x1 
						- (yyy[kk].xx - para.lx*para.x0);
			yyy[kk].yy =              + para.ly*para.y1 
						- (yyy[kk].yy - para.ly*para.y0);
		}
	}
	
	for(kk=para.np; kk<para.np+4; kk++){
		
			yyy[kk].xx = 0.0;
			yyy[kk].yy = 0.0;
			
	}
	
	puts("");
	puts("  particle position OK");
	puts("");
	
}

