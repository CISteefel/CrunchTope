    WRITE(*,*)
    WRITE(*,*) ' Flow will be calculated'
    WRITE(*,*)
   
      !  Look for information on permeability, pressure, and pumping or injection wells
      !  First, check to see whether permeability distribution is to be read from file

      readperm = .false.
      npermx = 0
      npermy = 0
      npermz = 0
      CALL read_permfile(nout,nx,ny,nz,permfile,lfile,readperm,PermFileFormat)

      IF (readperm) THEN

        permxfile = ' '
        permyfile = ' '
        permzfile = ' '

        WRITE(iunit2,*)
        WRITE(iunit2,*) '  Reading permeabilities from file: ',permfile(1:lfile)
        WRITE(iunit2,*)

        IF (PermFileFormat == 'SingleFile3D') THEN

          INQUIRE(FILE=permfile,EXIST=ext)
          IF (.NOT. ext) THEN
            WRITE(*,*)
            WRITE(*,*) ' 3D permeability file not found: ',permfile(1:lfile)
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF

          OPEN(UNIT=23,FILE=permfile,STATUS='old',ERR=8005)
          FileTemp = permfile
          CALL stringlen(FileTemp,FileNameLength)
          DO jz = 1,nz
            DO jy = 1,ny
              DO jx = 1,nx
                READ(23,*,END=1020) xdum,ydum,zdum,permx(jx,jy,jz),permdum,permy(jx,jy,jz)
                permx(jx,jy,jz) = 0.001*permx(jx,jy,jz)/(9.81*997.075)
                permy(jx,jy,jz) = 0.001*permy(jx,jy,jz)/(9.81*997.075)
  !!               permz(jx,jy,jz) = permz(jx,jy,jz)/(9.81*997.075)
              END DO
            END DO
          END DO

          jz = 1
          do jy = 1,ny
            permx(0,jy,jz) = permx(1,jy,jz)
            permx(nx+1,jy,jz) = permx(nx,jy,jz)
          end do

          perminx = permx
          perminy = permy
          perminx = permx

          CLOSE(UNIT=23,STATUS='keep')

        ELSE            !! Else block

          permxfile(1:lfile) = permfile(1:lfile)
          permxfile(lfile+1:lfile+2) = '.x'
          INQUIRE(FILE=permxfile,EXIST=ext)
          IF (.NOT. ext) THEN
            WRITE(*,*)
            WRITE(*,*) ' X permeability file not found: ',permxfile(1:lfile+2)
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
          
          OPEN(UNIT=23,FILE=permxfile,STATUS='old')
          FileTemp = permxfile
          CALL stringlen(FileTemp,FileNameLength)
          IF (PermFileFormat == 'ContinuousRead') THEN
            READ(23,*,END=1020) (((permx(jx,jy,jz),jx=0,nx+1),jy=1,ny),jz=1,nz)
          ELSE IF (PermFileFormat == 'SingleColumn') THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 0,nx+1
                  READ(23,*,END=1020) permx(jx,jy,jz)
                END DO
              END DO
            END DO
            
          ELSE IF (PermFileFormat == 'FullForm') THEN
            IF (ny > 1 .AND. nz > 1) THEN
              DO jz = 1,nz
                DO jy = 1,ny
                  DO jx= 0,nx+1
                    READ(23,*,END=1020) xdum,ydum,zdum,permx(jx,jy,jz)
                  END DO
                END DO
              END DO
            ELSE IF (ny > 1 .AND. nz == 1) THEN
              jz = 1
              DO jy = 1,ny
                DO jx= 0,nx+1
                  READ(23,*,END=1020) xdum,ydum,permx(jx,jy,jz)
                END DO
              END DO
            ELSE
              jz = 1
              jy = 1
              DO jx= 0,nx+1
                READ(23,*,END=1020) xdum,permx(jx,jy,jz)
              END DO
            END IF
          ELSE IF (PermFileFormat == 'Unformatted') THEN
            READ(23,END=1020) permx
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' X Permeability file format not recognized'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF

          CLOSE(UNIT=23,STATUS='keep')

          IF (ny /= 1) THEN
            
            permyfile(1:lfile) = permfile(1:lfile)
            permyfile(lfile+1:lfile+2) = '.y'
            INQUIRE(FILE=permyfile,EXIST=ext)
            IF (.NOT. ext) THEN
              WRITE(*,*)
              WRITE(*,*) ' Y permeability file not found: ',permyfile(1:lfile+2)
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF
            
            OPEN(UNIT=23,FILE=permyfile,STATUS='old',ERR=8002)
            FileTemp = permyfile
            CALL stringlen(FileTemp,FileNameLength)
            IF (PermFileFormat == 'ContinuousRead') THEN
              READ(23,*,END=1020) (((permy(jx,jy,jz),jx=1,nx),jy=0,ny+1),jz=1,nz)
            ELSE IF (PermFileFormat == 'SingleColumn') THEN
              DO jz = 1,nz
                DO jy = 0,ny+1
                  DO jx= 1,nx
                    READ(23,*,END=1020) permy(jx,jy,jz)
                  END DO
                END DO
              END DO
            ELSE IF (PermFileFormat == 'FullForm') THEN
              IF (ny > 1 .AND. nz > 1) THEN
                DO jz = 1,nz
                  DO jy = 0,ny+1
                    DO jx= 1,nx
                      READ(23,*,END=1020) xdum,ydum,zdum,permy(jx,jy,jz)
                    END DO
                  END DO
                END DO
              ELSE IF (ny > 1 .AND. nz == 1) THEN
                jz = 1
                DO jy = 0,ny+1
                  DO jx= 1,nx
                    READ(23,*,END=1020) xdum,ydum,permy(jx,jy,jz)
                  END DO
                END DO
              ELSE
                CONTINUE
              END IF
            ELSE IF (PermFileFormat == 'Unformatted') THEN
              READ(23,END=1020) permy
            ELSE
              WRITE(*,*)
              WRITE(*,*) ' Y Permeability file format not recognized'
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF
            CLOSE(UNIT=23,STATUS='keep')
          END IF

          IF (nz /= 1) THEN
            
            permzfile(1:lfile) = permfile(1:lfile)
            permzfile(lfile+1:lfile+2) = '.z'
            INQUIRE(FILE=permzfile,EXIST=ext)
            IF (.NOT. ext) THEN
              WRITE(*,*)
              WRITE(*,*) ' Z permeability file not found: ',permzfile(1:lfile+2)
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF
            
            OPEN(UNIT=23,FILE=permzfile,STATUS='old',ERR=8003)
            FileTemp = permzfile
            CALL stringlen(FileTemp,FileNameLength)
            IF (PermFileFormat == 'ContinuousRead') THEN
              READ(23,*,END=1020) (((permz(jx,jy,jz),jx=1,nx),jy=1,ny),jz=0,nz+1)
            ELSE IF (PermFileFormat == 'SingleColumn') THEN
              DO jz = 0,nz+1
                DO jy = 1,ny
                  DO jx= 1,nx
                    READ(23,*,END=1020) permz(jx,jy,jz)
                  END DO
                END DO
              END DO
            ELSE IF (PermFileFormat == 'FullForm') THEN
              IF (ny > 1 .AND. nz > 1) THEN
                DO jz = 0,nz+1
                  DO jy = 1,ny
                    DO jx= 1,nx
                      READ(23,*,END=1020) xdum,ydum,zdum,permz(jx,jy,jz)
                    END DO
                  END DO
                END DO
              ELSE
                CONTINUE
              END IF
            ELSE IF (PermFileFormat == 'Unformatted') THEN
              READ(23,END=1020) permz
            ELSE
              WRITE(*,*)
              WRITE(*,*) ' Z Permeability file format not recognized'
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF
            CLOSE(UNIT=23,STATUS='keep')
          END IF

        END IF

        permmaxX = 0.0d0
        permmaxy = 0.0d0
        permminX = 1.0d0
        permminY = 1.0d0

        DO jz = 1,nz
          DO jy = 1,ny
            DO jx = 1,nx

              if (permx(jx,jy,jz) > permmaxX) then
                permmaxX = permx(jx,jy,jz)
              end if
              if (permY(jx,jy,jz) > permmaxY) then
                permmaxY = permY(jx,jy,jz)
              end if
              if (permx(jx,jy,jz) < permminX) then
                permminX = permx(jx,jy,jz)
              end if
              if (permy(jx,jy,jz) < permminy) then
                permminY = permy(jx,jy,jz)
              end if

            END DO
          END DO
        END DO

        write(*,*) ' Internal MinMax in X: ', permminX,permmaxX
        write(*,*) ' Internal MinMax in Y: ', permminY,permmaxY
        write(*,*)

        perminx = permx
        perminy = permy
        perminz = permz

        GO TO 8004

        8001   WRITE(*,*) ' Error opening X permeability file: STOP'
        READ(*,*)
        STOP
        8002   WRITE(*,*) ' Error opening Y permeability file: STOP'
        READ(*,*)
        STOP
        8003   WRITE(*,*) ' Error opening Z permeability file: STOP'
        READ(*,*)
        8005   WRITE(*,*) ' Error opening 3D permeability file: STOP'
        READ(*,*)

        8004    CONTINUE

      END IF

      ALLOCATE(permzonex(0:mperm))
      ALLOCATE(permzoney(0:mperm))
      ALLOCATE(permzonez(0:mperm))

      ALLOCATE(jxxpermx_lo(mperm))
      ALLOCATE(jxxpermx_hi(mperm))
      ALLOCATE(jyypermx_lo(mperm))
      ALLOCATE(jyypermx_hi(mperm))
      ALLOCATE(jzzpermx_lo(mperm))
      ALLOCATE(jzzpermx_hi(mperm))

      ALLOCATE(jxxpermy_lo(mperm))
      ALLOCATE(jxxpermy_hi(mperm))
      ALLOCATE(jyypermy_lo(mperm))
      ALLOCATE(jyypermy_hi(mperm))
      ALLOCATE(jzzpermy_lo(mperm))
      ALLOCATE(jzzpermy_hi(mperm))

      ALLOCATE(jxxpermz_lo(mperm))
      ALLOCATE(jxxpermz_hi(mperm))
      ALLOCATE(jyypermz_lo(mperm))
      ALLOCATE(jyypermz_hi(mperm))
      ALLOCATE(jzzpermz_lo(mperm))
      ALLOCATE(jzzpermz_hi(mperm))

      ! Reading permeability distribution directly from input file

      CALL read_permx(nout,nx,ny,nz,npermx)
      readpermx = .false.
      CALL read_permxfile(nout,nx,ny,nz,permxfile,lfile,readpermx,permxFileFormat)

      IF (readpermx) then
        
        permxfile(1:lfile) = permxfile(1:lfile)
        INQUIRE(FILE=permxfile,EXIST=ext)
        IF (.NOT. ext) THEN
          WRITE(*,*)
          WRITE(*,*) ' permx file not found: ',permxfile(1:lfile)
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
        OPEN(UNIT=23,FILE=permxfile,STATUS='old')
        FileTemp = permxfile
        CALL stringlen(FileTemp,FileNameLength)

        IF (permxFileFormat == 'ContinuousRead') THEN
          READ(23,*,END=1020) (((permx(jx,jy,jz),jx=0,nx+1),jy=1,ny),jz=1,nz)
        ELSE IF (permxFileFormat == 'SingleColumn') THEN
          DO jz = 1,nz
            DO jy = 1,ny
              DO jx= 1,nx
                READ(23,*,END=1020) permx(jx,jy,jz)
              END DO
            END DO
          END DO
          
        ELSE IF (permxFileFormat == 'FullForm') THEN
          
          IF (ny > 1 .AND. nz > 1) THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 1,nx
                  READ(23,*,END=1020) xdum,ydum,zdum,permx(jx,jy,jz)
                END DO
              END DO
            END DO
          ELSE IF (ny > 1 .AND. nz == 1) THEN
            jz = 1
            DO jy = 1,ny
              DO jx= 1,nx
                READ(23,*,END=1020) xdum,ydum,permx(jx,jy,jz)
              END DO
            END DO
          ELSE
            jz = 1
            jy = 1
            DO jx= 1,nx
              READ(23,*,END=1020) xdum,permx(jx,jy,jz)
            END DO
          END IF
        ELSE IF (permxFileFormat == 'Unformatted') THEN
          READ(23,END=1020) permx
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' VGalpha file format not recognized'
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
        
      ELSE
        IF (permzonex(0) == 0.0 .and. .NOT. ReadPerm) THEN
          WRITE(*,*)
          WRITE(*,*) ' No default X permeability given'
          WRITE(*,*) ' X permeability should be followed by "default" or blank string'
          WRITE(*,*) ' Or, turn off flow calculation (calculate_flow = false)'
          WRITE(*,*)
          STOP
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' Background X permeability = ',permzonex(0)
          WRITE(*,*)
        END IF

  ! First, initialize X permeability to default permeability (permzonex(0))

        IF (.NOT. ReadPerm) THEN
          perminx = permzonex(0)
        END IF

  !  Next, initialize permeability from various zones

        IF (npermx > 0) THEN
          DO l = 1,npermx
            DO jz = jzzpermx_lo(l),jzzpermx_hi(l)
              DO jy = jyypermx_lo(l),jyypermx_hi(l)
                DO jx = jxxpermx_lo(l),jxxpermx_hi(l)
                  perminx(jx,jy,jz) = permzonex(l)
                END DO
              END DO
            END DO
          END DO
        END IF

        permmaxX= 0.0
        permx = perminx
        permmaxX = MAXVAL(DABS(permx))

        DEALLOCATE(permzonex)
        DEALLOCATE(jxxpermx_lo)
        DEALLOCATE(jxxpermx_hi)
        DEALLOCATE(jyypermx_lo)
        DEALLOCATE(jyypermx_hi)
        DEALLOCATE(jzzpermx_lo)
        DEALLOCATE(jzzpermx_hi)

      END IF

      IF (ny == 1) THEN
        permy = 0.0
        perminy = 0.0
        DEALLOCATE(permzoney)
        DEALLOCATE(jxxpermy_lo)
        DEALLOCATE(jxxpermy_hi)
        DEALLOCATE(jyypermy_lo)
        DEALLOCATE(jyypermy_hi)
        DEALLOCATE(jzzpermy_lo)
        DEALLOCATE(jzzpermy_hi)
        
      ELSE

        readpermy = .false.
        CALL read_permyfile(nout,nx,ny,nz,permyfile,lfile,readpermy,permyFileFormat)

        IF (readpermy) THEN

          permyfile(1:lfile) = permyfile(1:lfile)
          INQUIRE(FILE=permyfile,EXIST=ext)
          IF (.NOT. ext) THEN
            WRITE(*,*)
            WRITE(*,*) ' permy file not found: ',permyfile(1:lfile)
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
          OPEN(UNIT=23,FILE=permyfile,STATUS='old')
          FileTemp = permyfile
          CALL stringlen(FileTemp,FileNameLength)
          jz = 1
          DO jy = 0,ny+1
            DO jx= 1,nx
              READ(23,*,END=1020) xdum,ydum,dum1
              IF (dum1<-20) THEN
                permy(jx,jy,1:nz)=0
              ELSE
                permy(jx,jy,1:nz)=10**dum1
              END IF
            END DO
          END DO
          
        ELSE
          CALL read_permy(nout,nx,ny,nz,npermy)
          IF (permzoney(0) == 0.0 .and. .NOT.ReadPerm) THEN
            WRITE(*,*)
            WRITE(*,*) ' No default Y permeability given'
            WRITE(*,*) ' Y permeability should be followed by "default" or blank string'
            WRITE(*,*) ' Or, turn off flow calculation (calculate_flow = false)'
            WRITE(*,*)
            STOP
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' Background Y permeability = ',permzoney(0)
            WRITE(*,*)
          END IF

          IF (.NOT. ReadPerm) THEN
            perminy = permzoney(0)
          END IF


          !  Next, initialize permeability from various zones

          IF (npermy > 0) THEN
            DO l = 1,npermy
              DO jz = jzzpermy_lo(l),jzzpermy_hi(l)
                DO jy = jyypermy_lo(l),jyypermy_hi(l)
                  DO jx = jxxpermy_lo(l),jxxpermy_hi(l)
                    perminy(jx,jy,jz) = permzoney(l)
                  END DO
                END DO
              END DO
            END DO
          END IF

          permmaxY = 0.0
          permy = perminy
          permmaxY = MAXVAL(DABS(permy))

          DEALLOCATE(permzoney)
          DEALLOCATE(jxxpermy_lo)
          DEALLOCATE(jxxpermy_hi)
          DEALLOCATE(jyypermy_lo)
          DEALLOCATE(jyypermy_hi)
          DEALLOCATE(jzzpermy_lo)
          DEALLOCATE(jzzpermy_hi)

        END IF
      END IF
      
      
      IF (MeterScaleFracture_Veins) THEN
          
        write(*,*) ' Entering MeterScaleFracture_Veins permeability field'
        write(*,*)
        jz = 1
        DO jy = 1,ny
          DO jx = 1,nx

            IF (jinit(jx,jy,1) == 3) THEN        !!!  Fracture
              perminx(jx,jy,1) = 1.0D-12
              permx(jx,jy,1)   = 1.0D-12
              perminy(jx,jy,1) = 1.0D-12
              permy(jx,jy,1)   = 1.0D-12
              porin(jx,jy,1)   = 0.90
              por(jx,jy,1)     = 0.90
              do k = 1,nrct
                volfx(k,jx,jy,1) = volin(k,jinit(jx,jy,1))
              end do
                
            ELSE IF (jinit(jx,jy,1) == 2) THEN  !!! Serpentine
              perminx(jx,jy,1) = 1.0D-15
              permx(jx,jy,1)   = 1.0D-15
              perminy(jx,jy,1) = 1.0D-15
              permy(jx,jy,1)   = 1.0D-15
              porin(jx,jy,1)   = 0.10
              por(jx,jy,1)     = 0.10
              do k = 1,nrct
                volfx(k,jx,jy,1) = volin(k,jinit(jx,jy,1))
              end do
                
            ELSE IF (jinit(jx,jy,1) == 1) THEN  !!! Rock matrix (peridotite)
              perminx(jx,jy,1) = 1.0D-20
              permx(jx,jy,1)   = 1.0D-20
              perminy(jx,jy,1) = 1.0D-20
              permy(jx,jy,1)   = 1.0D-20
              porin(jx,jy,1)   = 0.005
              por(jx,jy,1)     = 0.005
              do k = 1,nrct
                volfx(k,jx,jy,1) = volin(k,jinit(jx,jy,1))
              end do
                
            ELSE
              write(*,*) ' Material type (CONDITION) should be 1, 2, 3, or 4'
              write(*,*) jinit(jx,jy,1)
              write(*,*)
              read(*,*)
                
            END IF
            
          END DO
        END DO
        
        jz = 1
        jy = 1
        do jx = 1,nx
          
          perminx(jx,jy,1) = 1.0D-15
          permx(jx,jy,1)   = 1.0D-15
          perminy(jx,jy,1) = 1.0D-15
          permy(jx,jy,1)   = 1.0D-15
          porin(jx,jy,1)   = 0.80
          por(jx,jy,1)     = 0.80
          jinit(jx,jy,1)   = 5         !!! Frit at bottom of column
          do k = 1,nrct
            volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
          end do
              
        end do
        
    !!!      jz = 1
    !!!       jy = 255
    !!!      do jx = 1,nx
          
    !!!       perminx(jx,jy,1) = 1.0D-15
    !!!        permx(jx,jy,1)   = 1.0D-15
    !!!       perminy(jx,jy,1) = 1.0D-15
    !!!       permy(jx,jy,1)   = 1.0D-15
    !!!       porin(jx,jy,1)   = 7.00
    !!!       por(jx,jy,1)     = 7.00
    !!!      jinit(jx,jy,1)   = 6         !!! Separator
    !!!      satliq(jx,jy,jz) = 0.50
              
    !!!    end do
        
    !!!    saturationcond( 6 )= 0.50
        
    !!! Reset to constant permeability to test flow
        
 !!!       perminx = 1.0D-13
 !!!       permx   = 1.0D-13
 !!!       perminy = 1.0D-13
 !!!       permy   = 1.0D-13
        
        perminx(0,:,:)     = 0.d0
        perminx(126,:,:)   = 0.d0
        permx(0,:,:)       = 0.d0
        permx(126,:,:)     = 0.d0
        permy(:,0,:)       = 0.d0
        perminy(:,0,:)     = 0.d0
        
      END IF

      IF (nz == 1) THEN

        IF (nmmLogical .and. SerpentineFracture) THEN

          jz = 1
          DO jy = 1,ny
            DO jx = 1,nx
              if (jinit(jx,jy,1) == 2) then
                perminx(jx,jy,1) = 1.0D-14
                permx(jx,jy,1)   = 1.0D-14
                perminy(jx,jy,1) = 1.0D-14
                permy(jx,jy,1)   = 1.0D-14
              end if
              
              if (jx > 79 .and. jx < 89 .and. jy > 237 .and. jy < 241) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
              end if
              
              if (jx > 133 .and. jx < 41 .and. jy > 239 .and. jy < 241) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
              end if
              
              if (jx == 75 .and. jy > 238 .and. jy < 241) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
              end if
              
             if (jx == 2 .and. jy == 24) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
             
              if (jx > 181 .and. jx < 184 .and. jy == 1) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
              end if
              
              if (jx > 80 .and. jx < 93 .and. jy == 1) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
              end if
              
              if (jy > 208 .and. jy < 214 .and. jx == 131) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
              end if
              
             if (jx == 201 .and. jy == 240) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
             
             if (jx == 201 .and. jy == 239) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
             
             if (jx == 181 .and. jy == 1) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
             
             if (jx == 182 .and. jy == 1) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
             
             if (jx == 183 .and. jy == 1) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
             
             if (jx == 184 .and. jy == 1) then
                    jinit(jx,jy,jz) = 2
                    do k = 1,nrct
                      volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                    end do
                    perminx(jx,jy,1) = 1.0D-14
                    permx(jx,jy,1)   = 1.0D-14
                    perminy(jx,jy,1) = 1.0D-14
                    permy(jx,jy,1)   = 1.0D-14
             end if
          
            END DO
          END DO
          

          
        END IF

        permz = 0.0
        perminz = 0.0
        DEALLOCATE(permzonez)
        DEALLOCATE(jxxpermz_lo)
        DEALLOCATE(jxxpermz_hi)
        DEALLOCATE(jyypermz_lo)
        DEALLOCATE(jyypermz_hi)
        DEALLOCATE(jzzpermz_lo)
        DEALLOCATE(jzzpermz_hi)

      ELSE
        
        CALL read_permz(nout,nx,ny,nz,npermz)
        
        IF (permzonez(0) == 0.0 .and. .NOT.ReadPerm) THEN
          WRITE(*,*)
          WRITE(*,*) ' No default Z permeability given'
          WRITE(*,*) ' Z permeability should be followed by "default" or blank string'
          WRITE(*,*) ' Or, turn off flow calculation (calculate_flow = false)'
          WRITE(*,*)
          STOP
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' Background Z permeability = ',permzonez(0)
          WRITE(*,*)
        END IF

!       Initialize Y permeability to default permeability (permzonez(0))

        IF (.NOT. ReadPerm) THEN
          perminz = permzonez(0)
          permz = permzonez(0)
        END IF

     !  Next, initialize permeability from various zones

        IF (npermz > 0) THEN
          DO l = 1,npermz
            DO jz = jzzpermz_lo(l),jzzpermz_hi(l)
              DO jy = jyypermz_lo(l),jyypermz_hi(l)
                DO jx = jxxpermz_lo(l),jxxpermz_hi(l)
                  perminz(jx,jy,jz) = permzonez(l)
                END DO
              END DO
            END DO
          END DO
        END IF

        permmaxz = 0.0
        permz = perminz
        permmaxz = MAXVAL(DABS(permz))

        DEALLOCATE(permzonez)
        DEALLOCATE(jxxpermz_lo)
        DEALLOCATE(jxxpermz_hi)
        DEALLOCATE(jyypermz_lo)
        DEALLOCATE(jyypermz_hi)
        DEALLOCATE(jzzpermz_lo)
        DEALLOCATE(jzzpermz_hi)

      END IF