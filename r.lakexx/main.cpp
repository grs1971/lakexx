/****************************************************************************
 *
 * MODULE:       r.lakexx
 * AUTHOR(S):    Gordan Stuhne
 * PURPOSE:      Reads in UTGSM gia files.
 *
 * COPYRIGHT:    (C) 2020
 *
 *               This program is free software under the GNU General Public
 *   	    	 License (>=v2). Read the file COPYING that comes with GRASS
 *   	    	 for details.
 *
 *****************************************************************************/
     
    
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <iostream>
#include <string>
#include <vector>
#include <set>
#include <functional>
#include <cmath>
using std::string;
using std::vector;
using std::set;
using std::greater;
using std::less;
using std::sqrt;

extern "C" {
#include <grass/gis.h>
#include <grass/raster.h>
#include <grass/glocale.h>
}

class rastin {
public:
  rastin(const char *key,const char *desc) {
    inopt = G_define_standard_option(G_OPT_R_INPUT);
    inopt->description = desc;
    inopt->key = key;
    inopt->required = YES;
  }

  void start() {
    inr=inopt->answer;
    if (inr==NULL) return;
    infd_inr = Rast_open_old(inr, "");
    inrast_inr = Rast_allocate_d_buf();
  }
    
  void done() {
    if (inr==NULL) return;
    G_free(inrast_inr);
    Rast_close(infd_inr);
  }

  void getrow(int r) {
    if (inr==NULL) return;
    Rast_get_d_row(infd_inr, (DCELL *)inrast_inr,r);
  }

  double getcol(int c) {
    return (inr==NULL)?0.0:((DCELL *) inrast_inr)[c];
  }

  bool iscolnull(int c) {
    if (inr==NULL) return true;
    DCELL d_inr = ((DCELL *) inrast_inr)[c];
    return Rast_is_d_null_value(&d_inr);
  }

private:
  struct Option *inopt;
  int infd_inr;
  char *inr;
  void *inrast_inr;
};

class rastout {
public:
  rastout(const char *key,const char *desc) {
    outopt = G_define_standard_option(G_OPT_R_OUTPUT);
    outopt->description = desc;
    outopt->key = key;
    outopt->required = NO;
    
  }

  void start() {
    gisnam=outopt->answer;
    if (gisnam==NULL) return;
      
    outrast = Rast_allocate_d_buf();    
    outfd = Rast_open_new(gisnam, DCELL_TYPE);
  }
    
  void done() {
    if (gisnam==NULL) return;
    struct History history;	/*metadata */

    G_free(outrast);
    Rast_close(outfd);
    
    Rast_short_history(gisnam, "raster", &history);
    Rast_command_history(&history);
    Rast_write_history(gisnam, &history);
  }

  void addrow() {
    if (gisnam==NULL) return;
    Rast_put_d_row(outfd, outrast);
  }

  void setcol(int c,double v) {
    if (gisnam==NULL) return;
    outrast[c] = v;
  }

  void setcolnull(int c) {
    if (gisnam==NULL) return;
    Rast_set_d_null_value(&outrast[c], 1);
  }
private:
  struct Option *outopt;
  const char *gisnam;
  int outfd;
  DCELL *outrast;
};

struct patch {
  patch(int i,bool g=true) : id(i),glac(g) {}
    
  int id;
  bool glac;
};

struct LakeXX {
  LakeXX(int nnx,int nny,int nnsten) : nx(nnx),ny(nny),nsten(nnsten) {
    dem = new float[nx*ny];
    ice = new float[nx*ny];
    ldepth = new float[nx*ny];
    mask = new int[nx*ny];
    patches = new patch *[nx*ny];
    for (int i=0; i<nx*ny; i++) {
      ldepth[i] = 0.0;
      mask[i] = 0;
    }
    ocn = newpatch(false);
  }
  
  ~LakeXX() {
    delete[] dem;
    delete[] ice;
    delete[] ldepth;
    delete[] mask;
    delete[] patches;
  }

  void setdemice(int i,int j,float vd,float vi) {
    dem[i*ny + j] = vd;
    ice[i*ny + j] = vi;
    patches[i*ny + j] = (vd==1.e8)?ocn:NULL;
    mask[i*ny + j] = (vd==1.e8)?ocn->id:0;
  }

  void getldepthmask(int i,int j,float *ld,float *lm) {
    *ld = ldepth[i*ny + j]; 
    *lm = mask[i*ny + j]; 
  }

  void mergepatches(patch *p1,patch *p2) {
    if (p2->id<=p1->id) return;
    int p1i = p1->id, p2i = p2->id;
    for (int i=0; i<patchlist.size(); i++) {
      if (patchlist[i]->id == p2i) {
	patchlist[i]->id = p1i;
      }
    }
  }

  void clearglacflg(patch *p1) {
    for (int i=0; i<patchlist.size(); i++) {
      if (patchlist[i]->id == p1->id) {
	patchlist[i]->glac = false;
      }
    }
  }

  void celltopatch(float h) {
    const int di[8] = { 1,-1,0, 0,1, 1,-1,-1 };
    const int dj[8] = { 0, 0,1,-1,1,-1, 1,-1 };
    for (int i=0; i<nx; i++) {
      for (int j=0; j<ny; j++) {
	int ind = i*ny + j;
	if (dem[ind] + 0.91 * ice[ind] < h) {
	  for (int ingb=0; ingb<nsten-1; ingb++) {
	    int
	      i2=i+di[ingb],
	      j2=j+dj[ingb],
	      ind2=((i2<0||i2==nx||j2<0||j2==ny)?-1:(i2*ny+j2));
	    patch *p2 = (ind2 == -1)?ocn:patches[ind2];
	    if (p2 != NULL) {
	      patch *p1 = patches[ind];
	      if (ice[ind] == 0.0 && p2->glac) clearglacflg(p2);
	      if (p1 != NULL) {
		if (ice[ind] == 0.0 && p1->glac) clearglacflg(p1);
		mergepatches(p1,p2);
		mergepatches(p2,p1);
	      } else {
		patches[ind] = p2;
	      }
	    }
	  }
	  if (patches[ind] == NULL) {
	    patches[ind] = newpatch(true);
	    if (ice[ind]==0.0) patches[ind]->glac = false;
	  }
	}
      }
    }
  }

  void patchlabel(float h,bool lblocn=false) {
    for (int i=0; i<nx; i++) {
      for (int j=0; j<ny; j++) {
	int ind = i*ny + j;
	if (patches[ind] != NULL &&
	    (patches[ind]->id != ocn->id || lblocn) &&
	    !(patches[ind]->glac) ) {
	  mask[ind] = patches[ind]->id;
	  ldepth[ind] = h;
	}
      }
    }
  }

  void reset() {
    for (int i=0; i<patchlist.size(); i++) {
      delete patchlist[i];
    }
    patchlist.clear();
    ocn = newpatch(false);
    for (int i=0; i<nx*ny; i++) {
      ldepth[i] = 0.0;
      if (mask[i] != 1) {
	mask[i] = 0;
	patches[i] = NULL;
      } else {
	patches[i] = ocn;
      }
    }
    
    
  }
  
  void dosim(int niter,float h1,float h2) {
    celltopatch(0.0);
    patchlabel(0.0,true);
    reset();
    for (int i=0; i<niter; i++) {
      float h = h1 + (h2-h1)*((niter==1)?0:(float(i)/float(niter-1)));
      celltopatch(h);
      patchlabel(h);
    }

  }
  
  patch *newpatch(bool g=true) {
    int nid;
    nid = patchlist.size()+1;
    
    patch *n = new patch(nid,g);
    patchlist.push_back(n);
    return n;
  }
  
  int nx,ny,nsten;
  float *dem,*ice,*ldepth;
  int *mask;
  patch **patches,*ocn;
  vector<patch *> patchlist;
};
  
int main(int argc, char *argv[]) 
{
    int nrows, ncols;
    int row, col;
    struct GModule *module;
    struct Cell_head region;
    struct Option *hmin,*hmax,*niter,*nsten;

    G_gisinit(argv[0]);
    module = G_define_module();
    G_add_keyword(_("raster"));
    module->description = _("LakeXX algorithm.");

    hmin = G_define_option();
    hmin->key = "hmin";
    hmin->type = TYPE_DOUBLE;
    hmin->required = YES;
    hmin->description = _("Minimum lake level (m)");

    hmax = G_define_option();
    hmax->key = "hmax";
    hmax->type = TYPE_DOUBLE;
    hmax->required = YES;
    hmax->description = _("Maximum lake level (m)");

    niter = G_define_option();
    niter->key = "niter";
    niter->type = TYPE_INTEGER;
    niter->required = YES;
    niter->description = _("Number of iterations");

    nsten = G_define_option();
    nsten->key = "nsten";
    nsten->type = TYPE_INTEGER;
    nsten->required = YES;
    nsten->description = _("Number of stencil points (9 or 5)");

    
    rastin dem("dem","Digital elevation map");    
    rastin ice("ice","Ice thickness");    
    rastout ldepth("ldepth","Lake depth");
    rastout lmask("lmask","Lake patch id");
    
    /********************/ 
    if (G_parser(argc, argv))
        exit(EXIT_FAILURE);

    double
      hminv=atof(hmin->answer),
      hmaxv=atof(hmax->answer);
    int
      niterv=atof(niter->answer),
      nstenv=atof(nsten->answer);
    
    if (nstenv!=9 && nstenv!=5)
        G_fatal_error(_("Stencil point count nsten must be 5 or 9."));
    
    dem.start();
    ice.start();
    
    nrows = Rast_window_rows();
    ncols = Rast_window_cols();
    Rast_get_window(&region);
    
    LakeXX lxx(ncols,nrows,nstenv);
    
    for (row = 0; row < nrows; row++)
      {
	double
	  y = Rast_row_to_northing(row,&region);	
	dem.getrow(row);
	ice.getrow(row);
	
	for (col = 0; col < ncols; col++)
	  {
	    double
	      x = Rast_col_to_easting(col,&region);
	    lxx.setdemice(col,row,
			  (dem.iscolnull(col))?1.e8:dem.getcol(col),
			  (ice.iscolnull(col))?1.e8:ice.getcol(col));
	  }
      }
    dem.done();
    ice.done();
    lxx.dosim(niterv,hminv,hmaxv);
    
    ldepth.start();
    lmask.start();
    for (row = 0; row < nrows; row++)
      {
	double
	  y = Rast_row_to_northing(row,&region);	
	for (col = 0; col < ncols; col++)
	  {
	    double
	      x = Rast_col_to_easting(col,&region);
	    float vld,vms;
	    lxx.getldepthmask(col,row,&vld,&vms);
	    if (vms == 0) {
	      ldepth.setcolnull(col);
	      lmask.setcolnull(col);
	    } else {
	      ldepth.setcol(col,vld);
	      lmask.setcol(col,vms);
	    }
	  }
	ldepth.addrow();
	lmask.addrow();
      }
    ldepth.done();
    lmask.done();
    exit(EXIT_SUCCESS);
}
