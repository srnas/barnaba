from __future__ import absolute_import, division, print_function

import os
import sys
import weakref

import barnaba as bb
import mdtraj as md
import pytest
from comp_mine import comp

cwd = os.getcwd()
outdir = "%s/test/tmp" % cwd
refdir = "%s/test/reference/" % cwd
os.system("mkdir -p %s" % (outdir))

    
def test_ermsd_1():

    # align pdb to pdb with the same sequence
    fname = "%s/test/data/sample1.pdb" % cwd
    fname1 = "%s/test/data/sample2.pdb" % cwd
    
    dist = bb.ermsd(fname,fname1)
    stri = "".join([ "%14e \n" % (dd) for dd in dist])
    
    fh = open("%s/ermsd_01.test.dat" % outdir,'w')
    fh.write(stri)
    fh.close()

    comp("%s/ermsd_01.test.dat" % refdir)
    return 0

    
def test_ermsd_2():
    
    # align pdb to pdb with different sequence
    fname = "%s/test/data/4v7t-pdb-bundle3_G521_00006.align.pdb" % cwd
    fname1 = "%s/test/data/centroid_10.pdb" % cwd
    
    dist = bb.ermsd(fname,fname1)
    stri = "".join([ "%14e \n" % (dd) for dd in dist])
    fh = open("%s/ermsd_02.test.dat" % outdir,'w')
    fh.write(stri)
    fh.close()

    comp("%s/ermsd_02.test.dat" % refdir)
    return 0

    


def test_ermsd_3():
    
    fname = "%s/test/data/4v7t-pdb-bundle3_G521_00006.align.pdb" % cwd
    fname1 = "%s/test/data/centroid_10.pdb" % cwd
    
    dist = bb.ermsd(fname,fname1,cutoff=5.0)
    stri = "".join([ "%14e \n" % (dd) for dd in dist])
    fh = open("%s/ermsd_03.test.dat" % outdir,'w')
    fh.write(stri)
    fh.close()
    
    comp("%s/ermsd_03.test.dat" % refdir)
    return 0


def test_ermsd_4():
    
    # align trajectory to pdb
    fname = "%s/test/data/sample1.pdb" % cwd
    fname1 = "%s/test/data/samples.xtc" % cwd
    
    dist = bb.ermsd(fname,fname1,topology=fname)
    stri = "".join([ "%14e \n" % (dd) for dd in dist])
    fh = open("%s/ermsd_04.test.dat" % outdir,'w')
    fh.write(stri)
    fh.close()

    comp("%s/ermsd_04.test.dat" % refdir)
    return 0


def test_ermsd_releases_target_matrices(monkeypatch):
    top = os.path.join(cwd, "test", "data", "sample1.pdb")
    traj = md.load(os.path.join(cwd, "test", "data", "samples.xtc"), top=top)[:4]
    calc_gmat = bb.calc_mats.calc_gmat
    matrices = []

    def track_gmat(coords, cutoff):
        # Weak references let us observe when a matrix is no longer in use.
        # Only the reference matrix should survive between frames.
        assert all(previous() is None for previous in matrices[1:])
        matrix = calc_gmat(coords, cutoff)
        matrices.append(weakref.ref(matrix))
        return matrix

    monkeypatch.setattr(bb.calc_mats, "calc_gmat", track_gmat)
    distances = bb.ermsd_traj(traj[0], traj)
    assert distances.shape == (traj.n_frames,)
    assert distances[0] == 0.0


def test_ermsd_empty_trajectory():
    ref = md.load(os.path.join(cwd, "test", "data", "sample1.pdb"))
    with pytest.raises(ValueError):
        bb.ermsd_traj(ref, ref[:0])


test_ermsd_1()
