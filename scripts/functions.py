import numpy as np
from scipy.stats import pearsonr

#masks
pdo_mask=np.zeros((180,360))
amoc_mask1=np.zeros((180,360))
amoc_mask2=np.zeros((180,360))
#TODO: es fehlt mask_land,
#os.chdir('/Volumes/Xiao/observations/siconc/Had')
#filename = glob.glob('siconc_Had_1950_2020.1deg.ann.nc')[0]
#f = Dataset(filename, 'r')
#aa=f.variables['sic'][20,::]
#mask_land=aa.mask

#functions

def get_array(start,end,lev):
    a=np.arange(start,end,lev)
    return list(a[:len(a)//2])+list(a[len(a)//2+1:])


def get_globe_mean(var,lat):
    aa=np.cos(lat/180*np.pi)
    if len(np.shape(var))==3:
        bb=var*aa[None,None,:]
        cc=np.sum(bb,2)
        dd=np.sum(aa)
    if len(np.shape(var))==2:
        bb=var*aa[None,:]
        cc=np.sum(bb,1)
        dd=np.sum(aa)
    if len(np.shape(var))==1:
        bb=var*aa
        cc=np.sum(bb)
        dd=np.sum(aa)
    return cc/dd

def get_nh_mean(var,lat):
    aa=np.cos(lat/180*np.pi)
    index = np.argmax(lat>=0.)
    aa[:index] = 0.
    if len(np.shape(var))==3:
        bb=var*aa[None,None,:]
        cc=np.sum(bb,2)
        dd=np.sum(aa)
    if len(np.shape(var))==2:
        bb=var*aa[None,:]
        cc=np.sum(bb,1)
        dd=np.sum(aa)
    if len(np.shape(var))==1:
        bb=var*aa
        cc=np.sum(bb)
        dd=np.sum(aa)
    return cc/dd


def get_nho_mean(var,lat):
    aa = np.cos(lat/180.*np.pi)
    index = np.argmax(lat>=0.)
    aa[:index] = 0.
    bb=np.ones((np.size(var,-2),np.size(var,-1)))
    cc = bb*aa[:,None]
    cc[np.where(mask_land)] = 0.
    if len(np.shape(var))==3:
        return np.sum(np.sum(var*cc[None,:,:],2),1)/np.sum(np.sum(cc,1),0)
    if len(np.shape(var))==4:
        return np.sum(np.sum(var*cc[None,None,:,:],3),2)/np.sum(np.sum(cc,1),0)
    

def get_sho_mean(var,lat):
    aa = np.cos(lat/180.*np.pi)
    index = np.argmax(lat>=0.)
    aa[index:] = 0.
    bb=np.ones((np.size(var,-2),np.size(var,-1)))
    cc = bb*aa[:,None]
    cc[np.where(mask_land)] = 0.
    if len(np.shape(var))==3:
        return np.sum(np.sum(var*cc[None,:,:],2),1)/np.sum(np.sum(cc,1),0)
    if len(np.shape(var))==4:
        return np.sum(np.sum(var*cc[None,None,:,:],3),2)/np.sum(np.sum(cc,1),0)
    
    
def get_nho1_mean(var,lat):
    aa = np.cos(lat/180.*np.pi)
    index = np.argmax(lat>=0.)
    aa[:index] = 0.
    index = np.argmax(lat>60.)
    aa[index:] = 0.
    bb=np.ones((np.size(var,-2),np.size(var,-1)))
    cc = bb*aa[:,None]
    cc[np.where(mask_land)] = 0.
    if len(np.shape(var))==3:
        return np.sum(np.sum(var*cc[None,:,:],2),1)/np.sum(np.sum(cc,1),0)
    if len(np.shape(var))==4:
        return np.sum(np.sum(var*cc[None,None,:,:],3),2)/np.sum(np.sum(cc,1),0)
    

def get_sho1_mean(var,lat):
    aa = np.cos(lat/180.*np.pi)
    index = np.argmax(lat>=0.)
    aa[index:] = 0.
    index = np.argmax(lat>-60.)
    aa[:index] = 0.
    bb=np.ones((np.size(var,-2),np.size(var,-1)))
    cc = bb*aa[:,None]
    cc[np.where(mask_land)] = 0.
    if len(np.shape(var))==3:
        return np.sum(np.sum(var*cc[None,:,:],2),1)/np.sum(np.sum(cc,1),0)
    if len(np.shape(var))==4:
        return np.sum(np.sum(var*cc[None,None,:,:],3),2)/np.sum(np.sum(cc,1),0)


def get_sh_mean(var,lat):
    aa=np.cos(lat/180*np.pi)
    index = np.argmax(lat>0.)
    aa[index:] = 0.
    if len(np.shape(var))==3:
        bb=var*aa[None,None,:]
        cc=np.sum(bb,2)
        dd=np.sum(aa)
    if len(np.shape(var))==2:
        bb=var*aa[None,:]
        cc=np.sum(bb,1)
        dd=np.sum(aa)
    if len(np.shape(var))==1:
        bb=var*aa
        cc=np.sum(bb)
        dd=np.sum(aa)
    return cc/dd

def get_tropic_mean(var,lat):
    aa=np.cos(lat/180*np.pi)
    index2 = np.argmax(lat>30.)
    index1 = np.argmax(lat>-30.)
    aa[:index1] = 0
    aa[index2:] = 0
    if len(np.shape(var))==3:
        bb=var*aa[None,None,:]
        cc=np.sum(bb,2)
        dd=np.sum(aa)
    if len(np.shape(var))==2:
        bb=var*aa[None,:]
        cc=np.sum(bb,1)
        dd=np.sum(aa)
    if len(np.shape(var))==1:
        bb=var*aa
        cc=np.sum(bb)
        dd=np.sum(aa)
    return cc/dd

def get_arctic_mean(var,lat):
    aa=np.cos(lat/180*np.pi)
    index = np.argmax(lat>=65)
    aa[:index] = 0.
    
    if len(np.shape(var))==3:
        bb=var*aa[None,None,:]
        cc=np.nansum(bb,2)
        dd=np.nansum(aa)
    if len(np.shape(var))==2:
        bb=var*aa[None,:]
        cc=np.nansum(bb,1)
        dd=np.nansum(aa)
    if len(np.shape(var))==1:
        bb=var*aa
        cc=np.nansum(bb)
        dd=np.nansum(aa)
    return cc/dd

def get_so_mean(var,lat):
    aa=np.cos(lat/180*np.pi)
    index1 = np.argmax(lat>=-47.5)
    index2 = np.argmax(lat>=-72.5)
    aa[:index2] = 0.
    aa[index1:] = 0.
    if len(np.shape(var))==3:
        bb=var*aa[None,None,:]
        cc=np.sum(bb,2)
        dd=np.sum(aa)
    if len(np.shape(var))==2:
        bb=var*aa[None,:]
        cc=np.sum(bb,1)
        dd=np.sum(aa)
    if len(np.shape(var))==1:
        bb=var*aa
        cc=np.sum(bb)
        dd=np.sum(aa)
    return cc/dd
    
def get_arctic_mean_sic(var,lat):
    aa=np.cos(lat/180*np.pi)
    index = np.argmax(lat>=65.)
    aa[:index] = 0.
    bb=var*aa[None,:,None]
    cc=np.nansum(np.nansum(bb,2),1)
    dd=np.sum(aa)*180.
    return cc/dd

def get_regr(ind,var):
    var_=np.reshape(var,[np.size(var,0),-1])
    regressions,_ = np.polyfit(ind, var_, 1)
    regressions = regressions.reshape([np.size(var,1),np.size(var,2)])# 35 year    
    return regressions

def get_corr(ind,var):
    corr = np.zeros((np.size(var,1),np.size(var,2)))
    pval = np.zeros((np.size(var,1),np.size(var,2)))
    for i in range(np.size(var,1)):
        for j in range(np.size(var,2)):
            corr[i,j],pval[i,j] = pearsonr(ind,var[:,i,j])
    return corr,pval

def get_regr_nan(ind,var):
    regressions = np.zeros((np.size(var,1),np.size(var,2)))
    for i in range(np.size(var,1)):
        for j in range(np.size(var,2)):
            aa=var[:,i,j]
            if len(aa[~np.isnan(aa)])>2:
                    regressions[i,j],_ = np.polyfit(ind[~np.isnan(aa)],aa[~np.isnan(aa)],1)
            else:
                regressions[i,j] = np.nan
    return regressions

def get_corr_nan(ind,var):
    corr = np.zeros((np.size(var,1),np.size(var,2)))
    pval = np.zeros((np.size(var,1),np.size(var,2)))
    for i in range(np.size(var,1)):
        for j in range(np.size(var,2)):
            aa=var[:,i,j]
            if len(aa[~np.isnan(aa)])>2:
                corr[i,j],pval[i,j] = pearsonr(ind[~np.isnan(aa)],aa[~np.isnan(aa)])
            else:
                corr[i,j]=np.nan
    return corr,pval

def running_mean(var,window,axis=0,drop=False):
    if len(np.shape(var))==1:
        var_=np.zeros(len(var))
        for i in range(len(var)):
            if i<window//2:
                var_[i]=np.nan
            elif i>len(var)-window//2-1:
                var_[i]=np.nan
            else:
                var_[i]=np.mean(var[i-window//2:i+window//2+1])
    else:
        var_=np.zeros(np.shape(var))
        for i in range(np.size(var,0)):
            if i<window//2:
                var_[i,::]=np.nan
            elif i>len(var)-window//2-1:
                var_[i,::]=np.nan
            else:
                var_[i,::]=np.mean(var[i-window//2:i+window//2+1,::],0)
    if drop:
        return var_[window//2:-window//2]
    else:
        return var_

def eof_norm_mask(data,num,mask):
    if np.size(np.shape(data))==3:
        #data_=np.reshape(data,(np.size(data,0),np.size(data,1)*np.size(data,2)))
        data=data-[np.mean(data,0) for _ in range(np.size(data,0))]
        index=np.where(mask)
        data0=np.zeros((np.size(data,0),len(index[0])))
        for nn in range(len(index[0])):
            data0[:,nn]=data[:,index[0][nn],index[1][nn]]
        [ C, lamda, EOFs ] = np.linalg.svd( data0, full_matrices=0);

        ECs = C * lamda; # Expansion coefficients.
        if num ==1:
            EOF=np.zeros((np.size(data,1),np.size(data,2)))
            for nn in range(len(index[0])):
                EOF[index[0][nn],index[1][nn]]=EOFs[0,nn]*np.std(ECs[:,0])
            PC=ECs[:,0]/np.std(ECs[:,0])
            vc=lamda[0]**2/(sum(lamda**2))
        else:
            PC=np.zeros((np.size(data,0),num))
            vc=np.zeros(num)
            EOF=np.zeros((np.size(data,1),np.size(data,2),num))
            for k in range(num):
                for nn in range(len(index[0])):
                    EOF[index[0][nn],index[1][nn],k]=EOFs[k,nn]*np.std(ECs[:,k])
                PC[:,k]=ECs[:,k]/np.std(ECs[:,k])
                vc[k]=lamda[k]**2/(sum(lamda**2))
    return EOF, PC, vc

def get_ensotype_index(var,lat,lon):
    ind1_lat = np.argmax(lat>-5)
    ind2_lat = np.argmax(lat>5)
    
    ind1_lon = np.argmax(lon>200)
    ind2_lon = np.argmax(lon>280)    
    
    ind3_lon = np.argmax(lon>210)
    ind4_lon = np.argmax(lon>240)

    ind5_lon = np.argmax(lon>240)
    ind6_lon = np.argmax(lon>270)
    
    
    aa=np.mean(np.mean(var[:,ind1_lat:ind2_lat,ind1_lon:ind2_lon],2),1)
    bb=np.mean(np.mean(var[:,ind1_lat:ind2_lat,ind3_lon:ind4_lon],2),1)
    cc=np.mean(np.mean(var[:,ind1_lat:ind2_lat,ind5_lon:ind6_lon],2),1)
    
    return np.sign(aa)*np.abs(aa)**0.3*(cc-bb)


def get_enso(var,lat,lon):
    ind1_lat = np.argmax(lat>-5)
    ind2_lat = np.argmax(lat>5)
    
    ind1_lon = np.argmax(lon>210)
    ind2_lon = np.argmax(lon>270)    

    
    aa=np.mean(np.mean(var[:,ind1_lat:ind2_lat,ind1_lon:ind2_lon],2),1)
    
    return aa
    
def get_seas_clim(var):
    seas = np.zeros((4,180,360))
    var[np.where(np.abs(var)>1000)]=np.nan
    for i in range(4):
        seas[i,::]=np.nanmean(var[i:120:4,::],0)
    return seas
                 
def get_seas_anom(var,seas_clim):
    var1=np.zeros(np.shape(var))
    for i in range(np.size(var,0)):
        var1[i,::] = var[i,::] - seas_clim[np.mod(i,4),::]
    return var1


def get_pdo3(var,pdo_mask): 
    if len(np.shape(var))==2:
        return np.sum(var*pdo_mask) #TODO:pdo ist nicht definiert, geändert auf pdo_mask!
    if len(np.shape(var))==3:
        aa=np.zeros(np.size(var,0))
        for i in range(np.size(var,0)):
            aa[i]=np.sum(var[i,:,:]*pdo_mask)
        return aa
    if len(np.shape(var))==4:
        aa=np.zeros((np.size(var,0),np.size(var,1)))
        for i in range(np.size(var,0)):
            for j in range(np.size(var,1)):
                aa[i,j]=np.sum(var[i,j,:,:]*pdo_mask)
        return aa

def get_amoc(var,amoc_mask1,amoc_mask2):
    if len(np.shape(var))==2:
        return np.sum(var*amoc_mask1)/np.sum(amoc_mask1)-np.sum(var*amoc_mask2)/np.sum(amoc_mask2)
    if len(np.shape(var))==3:
        aa=np.zeros(np.size(var,0))
        for i in range(np.size(var,0)):
            aa[i]=np.sum(var[i,::]*amoc_mask1)/np.sum(amoc_mask1)-np.sum(var[i,::]*amoc_mask2)/np.sum(amoc_mask2)
        return aa
    if len(np.shape(var))==4:
        aa=np.zeros((np.size(var,0),np.size(var,1)))
        for i in range(np.size(var,0)):
            for j in range(np.size(var,1)):
                aa[i,j]=np.sum(var[i,j,::]*amoc_mask1)/np.sum(amoc_mask1)-np.sum(var[i,j,::]*amoc_mask2)/np.sum(amoc_mask2)
        return aa
    
def get_AA(ts_globe,ts_arctic,ts_tropic,yrs,start_yr,end_yr,init_year):
    ind_start = start_yr - init_year
    ind_end = end_yr - init_year +1
    dhist1_globe=np.polyfit(yrs[ind_start:ind_end],ts_globe[ind_start:ind_end],1)[0]
    dhist1_arctic=np.polyfit(yrs[ind_start:ind_end],ts_arctic[ind_start:ind_end],1)[0]
    dhist1_tropic=np.polyfit(yrs[ind_start:ind_end],ts_tropic[ind_start:ind_end],1)[0]

    AA_hist = dhist1_arctic/dhist1_globe
    return AA_hist,dhist1_globe,dhist1_arctic,dhist1_tropic

def get_diff(var,start_yr,end_yr):
    year=np.arange(1960,2023,1)
    return np.polyfit(year[start_yr-1960:end_yr-1960],var[start_yr-1960:end_yr-1960],1)[0]

def get_diff1(var,start_yr,end_yr):
    year=np.arange(1965,2023,1)
    return np.polyfit(year[start_yr-1965:end_yr-1965],var[start_yr-1965:end_yr-1965],1)[0]