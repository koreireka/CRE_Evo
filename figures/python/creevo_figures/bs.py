"""Binding-site statistics of evolved cis-regulatory elements (CREs).

Everything here works on `mismatches`: for every replicate the number of mismatches of each TF's consensus
motif against every window of the evolved CRE.

    monomers   mismatches.shape = (replicates, 1 + T, L - l + 1)           (cognate TF first)
    dimers     mismatches.shape = (replicates, 1 + T, L - l + 1, 2)         (mismatches of the two half sites)

`creevo_figures.optimum.optimum_mismatches` produces these arrays for the optimum of any scan.
Occupancy of one window: rho = c / (c + exp(eps * k)) (monomer), c^2 / (c^2 + exp(eps * (k1 + k2) + Ec)) (dimer,
approximate), see the paper's Methods.
"""
from collections import Counter

import matplotlib
import numpy as np

from .plotting import colorFader  # noqa: F401  (re-exported for the notebooks)


def count_mismatches(a, b):
    """Mismatches of motif `a` against every window of sequence `b` (strings of digits)."""
    a = np.frombuffer(a.encode(), dtype=np.uint8)
    b = np.frombuffer(b.encode(), dtype=np.uint8)
    windows = np.lib.stride_tricks.sliding_window_view(b, len(a))
    return (windows != a).sum(axis=1).tolist()


def count_mismatches_dimer(a, b):
    """Mismatches of the two halves of a compound (dimer) motif `a` against every window of `b`: shape (windows, 2)."""
    h = len(a) // 2
    a = np.frombuffer(a.encode(), dtype=np.uint8)
    b = np.frombuffer(b.encode(), dtype=np.uint8)
    windows = np.lib.stride_tricks.sliding_window_view(b, len(a))
    neq = windows != a
    return np.stack([neq[:, :h].sum(axis=1), neq[:, h:].sum(axis=1)], axis=1).astype(int)


def window_contribution_dimer_approx(c, eps, k1, k2, ec):
    return c**2/(c**2+np.exp(eps*(k1+k2)+ec))

def window_contribution_dimer_full(c, eps, k1, k2, ec):
    return c**2/(c**2+c*np.exp(eps*k1+ec)+c*np.exp(eps*k2+ec)+np.exp(eps*(k1+k2)+ec) )

def window_contribution(c, eps, k):
    return c/(c+np.exp(eps*k))
    

def plot_fraction_of_sites_over_window(ax, mismatches, cmap, norm, eps, l, cmax, smallPlot=False, normto1=False):

    L=256
    
    lcol=cmap.N
    
    cognateM = mismatches[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    res = [Counter(col) for col in sorted_cognateM.T]
    sizegood=len(cognateM)

    maxrank=10
    tickstep=2

    minlong=2

    contribution = np.zeros((len(cognateM), L-l+1))
    for jj, sample in enumerate(sorted_cognateM):
        rho = np.array([cmax/(cmax+np.exp(k*eps)) for k in sample])
        contribution[jj] = np.cumsum(rho)/np.sum(rho)
    
    aveCont = contribution.mean(axis=0)

    for ii, sample in enumerate(res[:maxrank]):
        bottom = 0

        for k, kcount in sorted(sample.items()):
               
            fraction=kcount/sizegood*aveCont[ii]

            if normto1:
                color=cmap(norm(k/l))
            else:
                color=cmap(norm(k))
            ax.bar(ii+1, fraction, align='center', color=color, bottom=bottom, label=str(k))

            bottom+=fraction
            
    patches = [matplotlib.patches.Patch(color=cmap(k), label=str(k)) for k in range(0,l)]
    
   

    if smallPlot:
        lw=1.5
    else: lw=3

    w=0.8
    xx=np.arange(1-0.5,maxrank+1+0.5)
    
    ax.plot(xx, aveCont[:maxrank+1], drawstyle='steps-post', color='k', lw=lw, clip_on=False)

    ax.set_ylim(0,1)
    ax.set_xlim(0, maxrank+0.8)
    ax.set_xticks([1, 4,7, 10, maxrank+0.8])
    ax.set_xticklabels([1,4,7,10, ''])

    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)

    # ax.set_ylabel(r'$\ell=%d$'%l)

    ax.axhline(0.9, lw=1, color='k', ls='--')

def plot_fraction_of_sites_over_window_dimer(ax, mismatches, cmap, norm, eps, l, cmax, ec=0, normto1=False, approx=False, smallPlot=False, aggregate=False):

    L=256
    
    lcol=cmap.N

    mismatchesLong=mismatches.sum(axis=-1)
    cognateM = mismatchesLong[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    sorted_indices = np.argsort(cognateM, axis=1)

    sizegood=len(cognateM)

    maxrank=10
    tickstep=2

    contribution = np.zeros(cognateM.shape)


    #contribution from each site l=6
    cognateMshort = mismatches[:,0]
    sorted_cognateMshort = np.array([cognateMshort[i, sorted_indices[i]] for i in range(cognateMshort.shape[0])])

    sampleFirst = [Counter(col) for col in sorted_cognateMshort[:, :maxrank, 0].T]
    sampleSecond = [Counter(col) for col in sorted_cognateMshort[:, :maxrank, 1].T]

    for jj, sample in enumerate(sorted_cognateMshort):
        if approx:
            rho = np.array([window_contribution_dimer_approx(cmax, eps, k1, k2, ec) for k1, k2 in sample])
        else: 
            rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1, k2 in sample])
            
        contribution[jj] = np.cumsum(rho)/np.sum(rho)
    aveCont = contribution.mean(axis=0)

    if aggregate:
        res = [Counter(col) for col in sorted_cognateM.T]
        for ii, sample in enumerate(res[:maxrank]):
            bottom = 0
    
            for k, kcount in sorted(sample.items()):
                   
                fraction=kcount/sizegood*aveCont[ii]
    
                if normto1:
                    color=cmap(norm(k/l))
                else:
                    color=cmap(norm(k))
                ax.bar(ii+1, fraction, align='center', color=color, bottom=bottom, label=str(k))
    
                bottom+=fraction
                
        patches = [matplotlib.patches.Patch(color=cmap(k), label=str(k)) for k in range(0,l)]

    else:
        for ii, sample in enumerate(sampleFirst):
            bottom = 0
    
            for k, kcount in sorted(sample.items()):
                   
                fraction=kcount/sizegood*aveCont[ii]
                
                ax.bar(ii+1, fraction, align='edge', width=-0.4, color=cmap(norm(k)), bottom=bottom, label=str(k))
    
                bottom+=fraction
                
        
        for ii, sample in enumerate(sampleSecond):
            bottom = 0
    
            for k, kcount in sorted(sample.items()):
                   
                fraction=kcount/sizegood*aveCont[ii]
                
                ax.bar(ii+1, fraction, align='edge', width=0.4, color=cmap(norm(k)), bottom=bottom, label=str(k))
    
                bottom+=fraction
                
        patches = [matplotlib.patches.Patch(color=cmap(k), label=str(k)) for k in range(0,6)]

    if smallPlot:
        lw=1.5
    else: lw=3
        
    w=0.8
    xx=np.arange(1-0.5,maxrank+1+0.5)

    ax.plot(xx, aveCont[:maxrank+1], drawstyle='steps-post', color='k', lw=lw, clip_on=False)

    ax.set_ylim(0,1)
    ax.set_xlim(0, maxrank+0.8)
    ax.set_xticks([1, 4,7, 10, maxrank+0.8])
    ax.set_xticklabels([1,4,7,10, ''])

    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)

    # ax.set_ylabel(r'$\ell=%d$'%l)

    ax.axhline(0.9, lw=1, color='k', ls='--')
    

def get_significant_sites(mismatches, eps, l, cmax):

    L=256
    
    
    cognateM = mismatches[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)

    sizegood=len(cognateM)


    sig_sites = np.zeros((sizegood, l+1))
    
    contribution = np.zeros((len(cognateM), L-l+1))
    for jj, sample in enumerate(sorted_cognateM):
        rho = np.array([cmax/(cmax+np.exp(k*eps)) for k in sample])
        contribution[jj] = np.cumsum(rho)/np.sum(rho)
        
        idx = np.where(contribution[jj] >= 0.9)[0][0]

        for s in sample[:idx+1]:
            sig_sites[jj, s] += 1

    return sig_sites
        
    
def get_significant_sites_dimer(mismatches, eps, l, cmax, approx=False, ec=0, aggregate = False):

    L=256
    
    
    mismatchesLong=mismatches.sum(axis=-1)
    cognateM = mismatchesLong[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    sorted_indices = np.argsort(cognateM, axis=1)  

    #contribution from each site l=6
    cognateMshort = mismatches[:,0]
    sorted_cognateMshort = np.array([cognateMshort[i, sorted_indices[i]] for i in range(cognateMshort.shape[0])])

    if aggregate:
        sig_sites = np.zeros((len(cognateM), l+1))
    else:
        sig_sites = np.zeros((len(cognateM), l//2+1, l//2+1))

    for jj, sample in enumerate(sorted_cognateMshort):
        if approx:
            rho = np.array([window_contribution_dimer_approx(cmax, eps, k1, k2, ec) for k1, k2 in sample])
        else: 
            rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1, k2 in sample])
            
        contribution = np.cumsum(rho)/np.sum(rho) 
        
        idx = np.where(contribution >= 0.9)[0][0]

        if aggregate:
            for k1, k2 in sample[:idx+1]:
                sig_sites[jj, k1+k2] += 1
        else:
            for k1, k2 in sample[:idx+1]:
                sig_sites[jj, k1, k2] += 1

    return sig_sites
    
def strong_weak_fraction_of_sites_over_all(mismatches, eps, l, cmax):

    L=256
        
    cognateM = mismatches[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    sizegood=len(cognateM)

    maxrank=10
    tickstep=2

    minlong=2

    contributionStrong = np.zeros(len(sorted_cognateM))
    numStrong = np.zeros(len(sorted_cognateM))
    
    num = np.zeros(len(sorted_cognateM))
    
    for jj, sample in enumerate(sorted_cognateM):
        rho = np.array([window_contribution(cmax, eps, k) for k in sample])
            
        contribution = np.cumsum(rho)/np.sum(rho)
        num[jj] = np.where(contribution>=0.9)[0][0]+1  #plus one to make count form index

        strongIdx = np.where(rho>0.5)[0]
        numStrong[jj] = len(strongIdx)
        contributionStrong[jj] = np.sum(rho[strongIdx])/np.sum(rho)



    return contributionStrong.mean(), contributionStrong.std(), numStrong.mean(), numStrong.std(), num.mean(), num.std()

def strong_weak_fraction_of_sites_over_all_dimer(mismatches, eps, l, cmax, approx=False, ec=0):

    L=256
        
    mismatchesLong=mismatches.sum(axis=-1)
    cognateM = mismatchesLong[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    sorted_indices = np.argsort(cognateM, axis=1)  

    #contribution from each site l=6
    cognateMshort = mismatches[:,0]
    sorted_cognateMshort = np.array([cognateMshort[i, sorted_indices[i]] for i in range(cognateMshort.shape[0])])
    
    contributionStrong = np.zeros(len(sorted_cognateM))
    numStrong = np.zeros(len(sorted_cognateM))
    
    num = np.zeros(len(sorted_cognateM))
    
    for jj, sample in enumerate(sorted_cognateMshort):
        if approx:
            rho = np.array([window_contribution_dimer_approx(cmax, eps, k1, k2, ec) for k1, k2 in sample])
        else: 
            rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1, k2 in sample])
            
        contribution = np.cumsum(rho)/np.sum(rho)
        num[jj] = np.where(contribution>=0.9)[0][0]+1  #plus one to make count form index

        strongIdx = np.where(rho>0.5)
        numStrong[jj] = len(strongIdx[0])
        contributionStrong[jj] = np.sum(rho[strongIdx])/np.sum(rho)



    return contributionStrong.mean(), contributionStrong.std(), numStrong.mean(), numStrong.std(), num.mean(), num.std()

def numofLoci_specified(mismatches, eps, l, cmax):
    """
    number of bp specified in significant binding sites (~ contributing 90%)
    """
    
    L=256
        
    cognateM = mismatches[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    sizegood=len(cognateM)

    maxrank=10
    tickstep=2

    minlong=2

    numofLoci = np.zeros(len(sorted_cognateM))
    numofSigLoci =  np.zeros(len(sorted_cognateM))
    
    for jj, sample in enumerate(sorted_cognateM):
        rho = np.array([window_contribution(cmax, eps, k) for k in sample])
            
        contribution = np.cumsum(rho)/np.sum(rho)
        idx = np.where(contribution>=0.9)[0][0]  
        numofSigLoci[jj] = sum([l-k for k in sample[:idx+1]])

        numofLoci[jj] = sum([(l-k)/l for k in sample])

        

   
    return numofLoci, numofSigLoci, numofSigLoci.mean(), numofSigLoci.std()

def numofLoci_specified_dimer(mismatches, eps, l, cmax, dimer=False, approx=False, ec=0):
    """
    number of bp specified in significant binding sites (~ contributing 90%)
    """
    
    L=256
        
    mismatchesLong=mismatches.sum(axis=-1)
    cognateM = mismatchesLong[:,0]
    sorted_cognateM = np.sort(cognateM, axis=1)
    sorted_indices = np.argsort(cognateM, axis=1)  

    #contribution from each site l=6
    cognateMshort = mismatches[:,0]
    sorted_cognateMshort = np.array([cognateMshort[i, sorted_indices[i]] for i in range(cognateMshort.shape[0])])
    
    numofLoci = np.zeros(len(sorted_cognateM))
    numofSigLoci =  np.zeros(len(sorted_cognateM))
   
    for jj, sample in enumerate(sorted_cognateMshort):
        if approx:
            rho = np.array([window_contribution_dimer_approx(cmax, eps, k1, k2, ec) for k1, k2 in sample])
        else: 
            rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1, k2 in sample])
            
        contribution = np.cumsum(rho)/np.sum(rho) 
        
        idx = np.where(contribution >= 0.9)[0][0]


        numofSigLoci[jj] = sum([l-k1-k2 for k1,k2 in sample[:idx+1]])

        numofLoci[jj] = sum([(l-k1-k2)/l for k1, k2 in sample])

   
    return numofLoci, numofSigLoci, numofSigLoci.mean(), numofSigLoci.std()


def rho_absolute_value(mismatches, eps, l, cmax, eta=1):

    L=256
        
    cognateM = mismatches[:,0]
    noncognateM = mismatches[:,1:]
    

    contributionCognate = np.zeros(len(cognateM))
    contributionNonCognate = np.zeros(len(cognateM))

    
    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution(cmax, eps, k) for k in sample]) 
        contributionCognate[jj] = np.power(np.sum(rho), eta)

    for jj, sample in enumerate(noncognateM): 
        rho = np.array([np.power(np.sum([window_contribution(cmax, eps, k) for k in s]),eta) for s in sample])    
        contributionNonCognate[jj] += np.sum(rho)

    return contributionCognate.mean(), contributionCognate.std(), contributionNonCognate.mean(), contributionNonCognate.std()

def rho_absolute_value_dimer(mismatches, eps, l, cmax, ec=0):
    #only works for approximation
    L=256
        
    mismatchesLong=mismatches.sum(axis=-1)
    cognateM = mismatchesLong[:,0]
    noncognateM = mismatchesLong[:,1:]

    contributionCognate = np.zeros(len(cognateM))
    contributionNonCognate = np.zeros(len(cognateM))
    
    for jj, sample in enumerate(cognateM):
       rho = np.array([window_contribution_dimer_approx(cmax, eps, k, 0, ec) for k in sample])
       contributionCognate[jj] = np.sum(rho)

    for jj, sample in enumerate(noncognateM): 
        rho = np.array([window_contribution_dimer_approx(cmax, eps, k, 0, ec) for k in sample])
        contributionNonCognate[jj] += np.sum(rho)

    return contributionCognate.mean(), contributionCognate.std(), contributionNonCognate.mean(), contributionNonCognate.std()

def rho_onoff_absolute_value(mismatches, eps, l, cmax, eta=1):

    L=256

    cmin = cmax/100
    cognateM = mismatches[:,0]
    noncognateM = mismatches[:,1:]    

    contributionON = np.zeros(len(cognateM))
    contributionOFF = np.zeros(len(cognateM))

    
    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution(cmax, eps, k) for k in sample])    
        contributionON[jj] = np.power(np.sum(rho), eta)

    for jj, sample in enumerate(noncognateM): 
        rho = np.array([np.power(np.sum([window_contribution(cmin, eps, k) for k in s]),eta) for s in sample])    
        contributionON[jj] += np.sum(rho)


    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution(cmin, eps, k) for k in sample])    
        contributionOFF[jj] = np.power(np.sum(rho), eta)

    for jj, sample in enumerate(noncognateM): 
        rho = np.array([np.power(np.sum([window_contribution(cmax, eps, k) for k in s]),eta) for s in sample])    
        contributionOFF[jj] += np.sum(rho)

    return contributionON.mean(), contributionON.std(), contributionOFF.mean(), contributionOFF.std()

def rho_onoff_absolute_value_dimer(mismatches, eps, l, cmax, ec=0):

    L=256
    cmin = cmax/100
    
    mismatchesLong=mismatches.sum(axis=-1)
    cognateM = mismatchesLong[:,0]
    noncognateM = mismatchesLong[:,1:]

    contributionON = np.zeros(len(cognateM))
    contributionOFF = np.zeros(len(cognateM))

    
    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution_dimer_approx(cmax, eps, k, 0, ec) for k in sample])
        contributionON[jj] = np.sum(rho)

    for jj, sample in enumerate(noncognateM): 
        rho = np.array([window_contribution_dimer_approx(cmin, eps, k, 0, ec) for k in sample])
        contributionON[jj] += np.sum(rho)


    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution_dimer_approx(cmin, eps, k, 0, ec) for k in sample])
        contributionOFF[jj] = np.sum(rho)

    for jj, sample in enumerate(noncognateM): 
        rho = np.array([window_contribution_dimer_approx(cmax, eps, k, 0, ec) for k in sample])
        contributionOFF[jj] += np.sum(rho)

    return contributionON.mean(), contributionON.std(), contributionOFF.mean(), contributionOFF.std()


def rho_onoff_absolute_value_dimer_full(mismatches, eps, l, cmax, ec=0):
    """
    ON OFF contribution dimer full model
    """
    
    cmin = cmax/100
    
    #contribution from each site l=6
    cognateM = mismatches[:,0]
    noncognateM = mismatches[:,1:]
    
    contributionON = np.zeros(len(cognateM))
    contributionOFF = np.zeros(len(cognateM))
    
    
    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1,k2 in sample])
        contributionON[jj] = np.sum(rho)

    for jj, sample in enumerate(noncognateM): 
        for ss in sample:
            rho = np.array([window_contribution_dimer_full(cmin, eps, k1, k2, ec) for k1,k2 in ss])
            contributionON[jj] += np.sum(rho)


    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution_dimer_full(cmin, eps, k1, k2, ec) for k1,k2 in sample])
        contributionOFF[jj] = np.sum(rho)

    for jj, sample in enumerate(noncognateM):
        for ss in sample:
            rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1, k2 in ss])
            contributionOFF[jj] += np.sum(rho)

    return contributionON.mean(), contributionON.std(), contributionOFF.mean(), contributionOFF.std()

def rho_absolute_value_dimer_full(mismatches, eps, l, cmax, ec=0):
        
    #contribution from each site l=6
    cognateM = mismatches[:,0]
    noncognateM = mismatches[:,1:]

    contributionCognate = np.zeros(len(cognateM))
    contributionNonCognate = np.zeros(len(cognateM))
    
    for jj, sample in enumerate(cognateM): 
        rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1,k2 in sample])
        contributionCognate[jj] = np.sum(rho)

    for jj, sample in enumerate(noncognateM): 
        for ss in sample:
            rho = np.array([window_contribution_dimer_full(cmax, eps, k1, k2, ec) for k1, k2 in ss])
            contributionNonCognate[jj] += np.sum(rho)

    return contributionCognate.mean(), contributionCognate.std(), contributionNonCognate.mean(), contributionNonCognate.std()


def _use_int_mismatches():
    """Every function that takes `mismatches` converts it to int64 first: small integer dtypes (int8, as
    stored in the caches) would make np.exp(eps * k) a float16 that overflows for k >= 4."""
    import functools
    import inspect

    def wrap(f):
        names = list(inspect.signature(f).parameters)
        pos = names.index("mismatches")

        @functools.wraps(f)
        def g(*args, **kw):
            args = list(args)
            if len(args) > pos:
                args[pos] = np.asarray(args[pos]).astype(np.int64)
            elif "mismatches" in kw:
                kw["mismatches"] = np.asarray(kw["mismatches"]).astype(np.int64)
            return f(*args, **kw)
        return g

    for name, f in list(globals().items()):
        if inspect.isfunction(f) and f.__module__ == __name__ and "mismatches" in inspect.signature(f).parameters:
            globals()[name] = wrap(f)


_use_int_mismatches()
