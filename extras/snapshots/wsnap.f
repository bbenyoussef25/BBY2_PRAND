c     Visualization hook (Paper 4 figures; not part of the released code): write the
c     occupancy of the mid-depth plane x = npx/2 of this rank's slab as raw bytes
c     (y fastest, then local z): 0 empty, 1 cell.  File snap_<n>_r<rank>.raw.
      subroutine wsnap(x, npx, npy, npz, n, myid)
      integer*4 npx, npy, npz, n, myid, j, k, l, jm
      integer*4 x(npx,npy,0:npz+1)
      integer*1 b(npy,npz)
      character*32 fn
      jm = max(1, npx/2)
      do l=1,npz
         do k=1,npy
            b(k,l) = 0
            if (x(jm,k,l).ne.0 .and. x(jm,k,l).ne.9999) b(k,l) = 1
         end do
      end do
      write(fn,'(a,i1,a,i4.4,a)') 'snap_', n, '_r', myid, '.raw'
      open(unit=93,file=fn,access='stream',form='unformatted',
     >     status='replace')
      write(93) b
      close(93)
c     whole slab (x fastest, then y, then local z): 0 empty, 1 cell
      write(fn,'(a,i1,a,i4.4,a)') 'snap3d_', n, '_r', myid, '.raw'
      open(unit=93,file=fn,access='stream',form='unformatted',
     >     status='replace')
      do l=1,npz
         write(93) ((int(merge(1,0,x(j,k,l).ne.0 .and.
     >        x(j,k,l).ne.9999),1), j=1,npx), k=1,npy)
      end do
      close(93)
      end
