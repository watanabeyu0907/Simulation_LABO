// --------------------------------------------------
// 2021/02/01 Tomoaki Watamura @ Osaka UNIV.
// --------------------------------------------------



# include <stdio.h>
# include <stdlib.h>
# include <string.h>
# include <time.h>
# include <math.h>

# include <omp.h>
# include <mkl.h>


# define MAX(A, B) ((A)>(B) ? (A):(B))
# define MIN(A, B) ((A)<(B) ? (A):(B))
# define SGN(A) ((A)>0 ? (+1):(-1))

# define TRUE	1
# define FALSE	!TRUE


# define array1D(array, xx, type){				\
	array = (type *)calloc(xx, sizeof(type));	\
}

# define free1D(array, xx){		\
	free(array);				\
}

# define array2D(array, yy, xx, type){					\
	int jj;												\
	array = (type **)calloc(yy, sizeof(type *));		\
	for(jj=0; jj<yy; jj++){								\
		array[jj] = (type *)calloc(xx, sizeof(type));	\
	}													\
}

# define free2D(array, yy, xx){		\
	int jj;							\
	for(jj=0; jj<yy; jj++){			\
		free(array[jj]);			\
	}								\
	free(array);					\
}

# define array3D(array, zz, yy, xx, type){						\
	int jj, kk;													\
	array = (type ***)calloc(zz, sizeof(type **));				\
	for(kk=0; kk<zz; kk++){										\
		array[kk] = (type **)calloc(yy, sizeof(type *));		\
		for(jj=0; jj<yy; jj++){									\
			array[kk][jj] = (type *)calloc(xx, sizeof(type));	\
		}														\
	}															\
}

# define free3D(array, zz, yy, xx){	\
	int jj, kk;						\
	for(kk=0; kk<zz; kk++){			\
		for(jj=0; jj<yy; jj++){		\
			free(array[kk][jj]);	\
		}							\
		free(array[kk]);			\
	}								\
	free(array);					\
}

# define array_mg2D(array, level, yy, xx){										\
	array = (double ***)calloc(level, sizeof(double **));						\
	for(size_t lv=0; lv<level; lv++){											\
		array[lv] = (double **)calloc((yy >> lv) + 4, sizeof(double *));		\
		for(size_t jj=0; jj< (yy >> lv) + 4; jj++){								\
			array[lv][jj] = (double *)calloc((xx >> lv) + 4, sizeof(double));	\
		}																		\
	}																			\
}

# define free_mg2D(array, level, yy, xx){				\
	for(size_t lv=0; lv<level; lv++){					\
		for(size_t jj=0; jj< (yy >> lv) + 4; jj++){		\
			free(array[lv][jj]);						\
		}												\
		free(array[lv]);								\
	}													\
	free(array);										\
}


typedef struct{
	double lx;
	double ly;
	double lz;
	double wu;
	double ro1;
	double ro2;
	double mu1;
	double mu2;
	double gg;
	double si;
	double ca;
	
	double Cr;
	double Ep;
	double Re;
	int nx;
	int ny;
	int nz;
	double dx;
	double dy;
	double dz;
	double cT;
	double dT;
	
	double og;
	double ar;
	double Ri;
	double Ro;
	
	double idx;
	double idy;
	double idz;
	double idT;
	
	double bet;
	double gp1;
	double gp2;
	double idc;
	double eps_mtc;
	double eps_trn;
	
	
	int cx;
	int cy;
	int cz;
	int np;
	double Dp;
	double rop;
	double kn, kt;
	double en, et;
	double ed;
	double bt;
	double icx;
	double icy;
	double icz;
	
	int level;
	int count;
	
}spec;

//  new!!!20250513
typedef struct{
	double **xx;
	double **xy;
	double **yx;
	double **yy;
}tensor;
//  new!!!20250513


typedef struct{
	double **xx;
	double **yy;
}coord;

typedef struct{
	double *xx;
	double *yy;
}coord1;

typedef struct{
	double xx;
	double yy;
}coord0;

typedef struct {
    double x1, y1;
    double x2, y2;
} Segment;

typedef struct{
	double **xm;
	double **xp;
	double **ym;
	double **yp;
	double **cc;
	double **ic;
}pois_fnc;

typedef struct{
	double **xmxm;
	double **xpxp;
	double **ymym;
	double **ypyp;
	double **ymxm;
	double **ymxp;
	double **ypxm;
	double **ypxp;
	double **ccxx;
	double **ccyy;
}visc_fnc;

typedef struct{
	double ***rr;
	double ***rt;
	double ***ap;
	double ***at;
	double  **r0;
	double  **pp;
	double  **ee;
	double  **et;
	double  **ae;
} bicg_fnc;


// new
typedef struct{
	double dd;
	int je[16];
	double fn[16];
	double ft[16];
}dem_fnc;

typedef struct{
	int first;
	int last;
}dem_cell;



extern spec para;
extern int st_num;
extern int fpsnum;
extern int hevnum;
extern double pi;


