c     Visualization hook (Paper 4 figures; not part of the released code):
c     write this rank's slab as raw bytes (x fastest, then y, then local z),
c     0 empty, 1 cell, to gsnap_<n>_r<rank>.raw; rank 0 appends to snaps.txt.
      subroutine gsnap(x, npx, npy, npz, n, myid, iter, d_ay, cov)
      integer*4 npx, npy, npz, n, myid, iter, j, k, l
      integer*4 x(npx,npy,0:npz+1)
      real*4 d_ay, cov
      character*32 fn
      write(fn,'(a,i1,a,i4.4,a)') 'gsnap_', n, '_r', myid, '.raw'
      open(unit=93,file=fn,access='stream',form='unformatted',
     >     status='replace')
      do l=1,npz
         write(93) ((int(merge(1,0,x(j,k,l).ne.0 .and.
     >        x(j,k,l).ne.9999),1), j=1,npx), k=1,npy)
      end do
      close(93)
      if (myid.eq.0) then
         open(unit=94,file='snaps.txt',position='append')
         write(94,'(i2,1x,i7,1x,f10.4,1x,f10.7)') n, iter, d_ay, cov
         close(94)
      end if
      end
