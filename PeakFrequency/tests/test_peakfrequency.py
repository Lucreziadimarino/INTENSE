import numpy as np
import pytest
from peakfrequency import remove_aperiodic, find_peak, peak_frequency, reports_to_table
from peakfrequency import _blackman


def test_aperiodic():
    f=np.arange(1,65)/2
    s=3*f**-1.6
    out,b=remove_aperiodic(s,64,128,(2,20))
    np.testing.assert_allclose(b,[np.log(3),-1.6])
    np.testing.assert_allclose(out[3:40],1)
    np.testing.assert_array_equal(out[:3],s[:3])
    np.testing.assert_array_equal(out[40:],s[40:])
    m,coef=remove_aperiodic(np.column_stack([s,2*s]),64,128,(2,20))
    np.testing.assert_allclose(m[3:40],1)
    assert coef.shape==(2,2)


def test_smoother():
    x=np.arange(1.,8.)
    y=_blackman(x)
    assert y[0]==pytest.approx((.42*x[0]+.25*x[1]+.04*x[2])/.71)
    assert y[1]==pytest.approx((.25*x[0]+.42*x[1]+.25*x[2]+.04*x[3])/.96)
    np.testing.assert_allclose(_blackman(np.ones(7)),1)


def test_peak():
    f=np.arange(1,129)/4
    s=1+np.exp(-((f-10)/.6)**2)
    p=find_peak(s,64,256,(8,13),10,2,2)
    assert p.ok and p.peakHz==10 and p.peakBin==39


def test_short_range():
    p=find_peak(np.ones(64),128,128,(8,13),2,2,2)
    assert not p.ok and p.nsmooth==3


def test_subject():
    f=np.arange(1,129)/4
    s=f**-1.5*(1+5*np.exp(-((f-10)/.6)**2))
    y=np.column_stack([s,s,s]); ok,p,c,v,r=peak_frequency([y],64,256,(8,13),10,2,2,channels=[0,2],minValidChannels=2)
    assert ok and p[0]==10 and r[0]['validChannels']==[0,2]
    assert np.isnan(r[0]['RawSpec'][:,1]).all()
    assert list(reports_to_table(r).columns)==['OK','PF_Hz','CoG_Hz']
    ok,p,c,v,r=peak_frequency([y],64,256,(8,13),10,2,2,channels=[0],minValidChannels=2)
    assert not ok and np.isnan(p[0])


def test_dc():
    f=np.arange(129)/4
    s=np.ones_like(f); s[1:]=f[1:]**-2
    out,b=remove_aperiodic(s,64,256,(2,20),DC=True)
    np.testing.assert_allclose(out[8:81],1)
    with pytest.raises(ValueError): remove_aperiodic(s,64,256,(0,20),DC=True)
