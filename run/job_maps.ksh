
set -xv
ulimit -s
ulimit -s unlimited


CONFIG=XXCONFXX
CASE=XXCASEXX
CASE2=XXCASE2XX
CONFCASE=${CONFIG}-${CASE}   ; CONFCASE2=${CONFIG}-${CASE2}
DATA_DIR="XXDATA_DIRXX"
GRID_DIR="XXGRID_DIRXX"
DATA_DIR2="XXDATA_DIR2XX"
XIOS="XXXIOSFREQXX"

S_Y=XXSYEAXX 
E_Y=XXEYEAXX



. ../config_monarc.ksh

chkdir() { if [ ! -d $1 ] ; then mkdir -p $1 ; else echo $1 exists ; fi ; }

OUTFIGS=${INITDIR}/MAPS/FIGS-${CONFIG}/${CONFIG}-${CASE}
OUTNCDF=${INITDIR}/MAPS/NCDF-${CONFIG}/${CONFIG}-${CASE}
chkdir ${OUTFIGS}
chkdir ${OUTNCDF}

cd ${WPDIR}/MONARC/MAPS

cp ${INITDIR}/MAPS/CREG_maps_cont.py .
cp ${INITDIR}/MAPS/CREG_maps_func.py .
cp ${INITDIR}/MAPS/CREG_maps_obse.py .
cp ${DMONTOOLS}/src/checkfile.py .

getfiles=XXGETFILEXX
if [ $getfiles -eq 1 ] ; then 
	# main program
	# Get all necessary data input files
        for ZEXP in `echo ${CASE} ${CASE2}`   ;  do 
             ZCONFCASE=${CONFIG}-${ZEXP}
             ZDATA_DIR=${DATA_DIR}
	     if [ ${ZEXP} == ${CASE2} ]  ;then 
                  ZDATA_DIR=${DATA_DIR2}
             fi
	     chkdir ${CONFIG}/${ZCONFCASE}-MEAN
	     cd ${CONFIG}/${ZCONFCASE}-MEAN
	     cy=$S_Y
	     # loop over years
	     while [ $cy -le ${E_Y} ]  ; do 
	            chkdir $cy     ;  cd $cy 
	            chkdir ${XIOS} ;  cd ${XIOS}

	            # Monthly files 
	            file_base=${ZCONFCASE}_y${cy}m*
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_gridT.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_icemod.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_gridU.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_gridV.nc .

	            # Yearly files 
	            file_base=${ZCONFCASE}_y${cy}.${XIOS}
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_gridT.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_icemod.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_gridU.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_gridV.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_PSI.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_EKE.nc .
	            ln -sf  ${ZDATA_DIR}/${XIOS}/$cy/${file_base}_MOC.nc .
                    cd ../
                    chkdir 1m  ;  cd 1m
	            # Yearly files 
	            file_base=${ZCONFCASE}_y${cy}.1m
	            ln -sf  ${ZDATA_DIR}/1m/$cy/${file_base}_SBC_scalar.nc
                    
	            let cy=$cy+1
	            cd ../..
	     done

	     # Link to the initial state file
	     ln -sf  ${INI_DIR}/${INIT_FILE} ${CONFCASE}_init_gridT.nc
	
	     cd ../..
	done
	
	# link to the observations files
        chkdir DATA  ;  cd DATA
        ln -sf ${OBS_DIR}/OCEAN/phc3.0_annual.nc .
        ln -sf ${OBS_DIR}/OCEAN/EKE_DOT_based_2003-2014.nc .
        ln -sf ${OBS_DIR}/OCEAN/EKEGeos_CPOM_DOT_2003-2014_Yearlymean.nc .
        ln -sf ${OBS_DIR}/OCEAN/Full_DOT_data_Arco_2025_09.nc .
        ln -sf ${OBS_DIR}/OCEAN/Full_EKEGeos_data_Arco_2011-2024.nc .
        ln -sf ${OBS_DIR}/OCEAN/BFG_inc15cm_monthly_2011-2025_fromDOT_data_Arco.nc .
        ln -sf ${OBS_DIR}/OCEAN/BFG_inc15cm_monthly_2003-2014_fromCPOM_DOT.nc .
        ln -sf ${OBS_DIR}/OCEAN/MLD_MIMOC_based_monthlyClim_rhocrit0.1.nc .
        ln -sf ${OBS_DIR}/OCEAN/MIMOC_ML_v2.2_PT_S_MLP_Clim.nc .
        ln -sf ${OBS_DIR}/OCEAN/BeaufortGyreFWC-Obs-Proshutinsky_GRL2018_y2003-2017.nc .
        ln -sf ${OBS_DIR}/OCEAN/BGFWC_OI_2023.nc .
        ln -sf ${OBS_DIR}/OCEAN/BGFWC_OI_2023_2DGRID.nc .
        ln -sf ${OBS_DIR}/OCEAN/BGmask_2003to2014.nc .
        ln -sf ${OBS_DIR}/OCEAN/woa13_msk_1x1.nc .
        ln -sf ${OBS_DIR}/OCEAN/woa09_SalAbs_monthly_1deg_SA_CMA_drowned_Ex_L75_SM5.nc .
        ln -sf ${OBS_DIR}/OCEAN/woa09_ConTem_monthly_1deg_CT_CMA_drowned_Ex_L75_SM5.nc .
        ln -sf ${OBS_DIR}/OCEAN/EKE_table_Pangaea_lon_sorted_zero_nan_depth.txt .
        ln -sf ${OBS_DIR}/ICE/NSIDC-G02202-v6_sic_psn25_197811-202603_v06r00.nc .
        ln -sf ${OBS_DIR}/ICE/PIOMAS_icethic_interp${CONFIG}_1-12_1979-2024.nc
        cd ../

	# link the bathymetry file
	ln -sf ${GRID_DIR}/${BATH_FILE} Bathymetry.nc 

	# Get all necessary grid files
	chkdir ${CONFIG}/GRID
	cd ${CONFIG}/GRID
	ln -sf ${GRID_DIR}/${BATH_FILE} .
	if [ ! -f ${CONFCASE}_mesh_hgr.nc ] ; then ln -sf $GRID_DIR/${GRDH_FILE}  ${CONFCASE}_mesh_hgr.nc ; fi 
	if [ ! -f ${CONFCASE}_mesh_zgr.nc ] ; then ln -sf $GRID_DIR/${GRDZ_FILE}  ${CONFCASE}_mesh_zgr.nc ; fi
	if [ ! -f ${CONFCASE}_mask.nc ] ; then ln -sf $GRID_DIR/${MASK_FILE} ${CONFCASE}_mask.nc ; fi
	if [ ${CONFIG} == 'CREG12.L75' ] ; then ln -sf ${SCRATCHDIR}/CREG025.L75/GRID/CREG025.L75_byte_mask.nc CREG025.L75_mask.nc ; fi

	cd ../../
fi

pwd 

if [ $MACHINE == 'occigen' ] ;   then
   module purge
   module list

   export GEOS_DIR=/opt/software/occigen/libraries/geos/3.6.2
   export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$GEOS_DIR/lib
   module load intel/17.1
   module load python/2.7.12
fi

if [ ${PLT_MAP} -eq 1 ]  ;  then
   ./CREG_maps_geog.py 
   mv MONARC_ARC-GEOLOC.png ${INITDIR}/.
fi

for ZMAPS in `echo ${MAPS} ` ; do
    ./CREG_maps_y${S_Y}${E_Y}_${ZMAPS}.py 
    mv ${CONFCASE}*${ZMAPS}*${S_Y}*.png ${CONFCASE}_???_MLD*.png ${CONFCASE}_ML?Clim_*.png ${OUTFIGS}/.
    mv ${CONFCASE}*LGTS*.png ${INITDIR}/INTQUANT/FIGS-${CONFIG}/${CONFIG}-${CASE}/.
    mv ${CONFCASE}*BFG_metrics* ${INITDIR}/INTQUANT/FIGS-${CONFIG}/${CONFIG}-${CASE}/.
done

cp ./NETCDF/${CONFCASE}*.nc ${OUTNCDF}/.

ls -lrt 




