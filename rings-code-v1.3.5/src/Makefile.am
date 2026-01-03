bin_PROGRAMS = rings

rings_F90 = dcl.F90 chunk.F90 \
          parameters.F90 mendeleiev.f90 \
          ttable.F90 extra.f90 \
          ani.F90 msf.F90 trj.F90 vas.F90 pdb.F90 \
          lattice.F90 chemistry.F90 prepdata.F90 \
          voids.F90 \
          gr.F90 sq.f90 sk.F90 grfft.f90 \
          msd.F90 \
          dmtx.F90 dvtb.F90 \
          allocbonds.F90 bonds.F90 escs.F90 angles.F90 \
          initrings.F90 \
          rings.F90 rings2.F90 rings3.F90 rings4.F90 \
          trings.F90 primrings.F90 \
          recrings.F90 datarings.F90 bconsout.F90 \
          r-prop.F90 r-prop2.F90 r-prop3.F90 r-prop4.F90 r-prop5.F90 \
          barycr.F90 grrings.F90 \
          skrings.F90 \
          rfact.F90 \
          initchains.F90 chains.F90 rechains.F90 wchains.F90 \
          dxbc.F90 pathdx.F90 dx.F90 wrings.F90 \
          initmpi.F90 \
          mpirgr.F90 mpirbonds.F90 mpirangles.F90 \
          mpirvoids.F90 mpirmsd.F90 \
          mpiprings.F90 mpiprings2.F90 \
          write.F90 rings_main.F90

rings_f90 = utils.f90 \
          input.f90 \
          cqvf.f90 fzbt.f90 \
          allocrings.f90 allocprims.f90 \
          skrings2.f90 skrings3.f90 \
          cdqsr.f90 \
          dxplus.f90 debugdx.f90 \
          wgr.f90 wsq.f90 \
          wbonds.f90 wangles.f90 wmsd.f90 \
          wrprop.f90 wvoids.f90

DEFS = @FDEFS@

clean: clean-am
	-rm -f *.mod

rings_SOURCES = $(rings_F90) $(rings_f90)

