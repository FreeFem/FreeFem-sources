; Creating a FreeFem++ package for Microsoft Windows with Inno Setup
; $Id$
;;  m4 def
;; `DHOSTOS' = HOSTOS
;; `SIZEOFPTR' = SIZEOFPTR
;; ifelse(SIZEOFPTR,64, define(`SUFF64',`-64' ),define(`SUFF64',`' ))
;; define(IFMPI,ifelse(len(MPIPROG),0,; ,))
;; define(IFMGW32,ifelse(SIZEOFPTR,32,,;))
;; define(IFMGW64,ifelse(SIZEOFPTR,64,,;))
;; define(IFPETSC,ifelse(len(FFPETSC),0,; ,))


;; -- end def m4
; The Inno Setup configuration file WindowsPackage.iss is built from
; WindowsPackage.m4 with the command "make WindowsPackage.iss".

; No source file here. They are in the source tar ball.
; suppress -cs version no fltk to day , wait the next version
;  FH version 3.0-1
[Setup]
AppName=FreeFem++-win`'SIZEOFPTR-VERSION
AppVerName=FreeFem++ version VERSION (win SIZEOFPTR bits)
DefaultDirName={commonpf}\FreeFem++`'SUFF64
DefaultGroupName=FreeFem++`'SUFF64
PrivilegesRequired=admin
Compression=lzma
SolidCompression=yes
ChangesAssociations=yes
OutputBaseFilename=FreeFEM-VERSION-amd64-win`'SIZEOFPTR
ChangesEnvironment=yes
; a 64 bits program: installed in Program Files (not Program Files (x86)), also on Windows ARM (x64 emulation)
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible

[Dirs]
Name: "{app}";
; set writing permissions for  examples with write and  read files
Name: "{app}\examples\misc"; Permissions: everyone-full
Name: "{app}\examples\plugin"; Permissions: everyone-full
Name: "{app}\examples\tutorial"; Permissions: everyone-full
Name: "{app}\examples\3d"; Permissions: everyone-full
Name: "{app}\examples\3dSurf"; Permissions: everyone-full
Name: "{app}\examples\3dCurve"; Permissions: everyone-full
Name: "{app}\examples\examples"; Permissions: everyone-full
Name: "{app}\examples\eigen"; Permissions: everyone-full
; FreeVol (finite volumes): examples on the primal mesh and on the dual mesh
Name: "{app}\examples\freevol"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_advection_primal"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_bbm_primal"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_bbm_primal\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_euler_primal"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_euler_primal\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_igd_primal"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_igd_primal\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_swtopo_primal"; Permissions: everyone-full
Name: "{app}\examples\freevol\freevol_swtopo_primal\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_advection_dual"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_advection_dual\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_bbm_dual"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_bbm_dual\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_euler_dual"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_euler_dual\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_igd_dual"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_igd_dual\extra"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_swtopo_dual"; Permissions: everyone-full
Name: "{app}\examples\freevol_dualmesh\freevol_swtopo_dual\extra"; Permissions: everyone-full
Name: "{app}\idp"; Permissions: everyone-full
Name: "{app}\idp\help"; Permissions: everyone-full
IFMPI Name: "{app}\examples\mpi"; Permissions: everyone-full
IFMPI Name: "{app}\examples\hpddm"; Permissions: everyone-full
IFMPI Name: "{app}\examples\ffddm"; Permissions: everyone-full
IFMPI Name: "{app}\examples\bem"; Permissions: everyone-full

; PETSc
IFPETSC Name: "{app}\ff-petsc"; Permissions: everyone-full

[Files]
; README
Source: "README.md"; DestDir: "{app}"
Source: "readme\README_WINDOWS.md"; DestDir: "{app}"
Source: "readme\INNOVATION"; DestDir: "{app}"
;Source: "readme\AUTHORS"; DestDir: "{app}" ; the file disapear !!!! FH 
Source: "readme\BUGS"; DestDir: "{app}"
Source: "readme\COPYRIGHT"; DestDir: "{app}"
Source: "readme\COPYING"; DestDir: "{app}"
;Source: "README"; DestDir: "{app}"
;Source: "crimson-freefem++.zip"; DestDir: "{app}"
;Source: "0ldUserReadMe.txt"; DestDir: "{app}"

; Programs
Source: "src\bin-win32\FreeFem++.exe"; DestDir: "{app}"
Source: "freefem++.pref"; DestDir: "{app}"
ifelse(len(MPIPROG),0,; ,)Source: "src\bin-win32\FreeFem++-mpi.exe"; DestDir: "{app}"
ifelse(len(MPIPROG),0,; ,)Source: "src\mpi\ff-mpirun"; DestDir: "{app}"
Source: "ffhelp"; DestDir: "{app}"
Source: "ffhelp.bat"; DestDir: "{app}"
Source: "src\bin-win32\launchff++.exe"; DestDir: "{app}"
Source: "src\bin-win32\md2edp.exe"; DestDir: "{app}"
;
;   no freefem++-cs today see ALH (FH)
;Source: "src\bin-win32\FreeFem++-cs.exe"; DestDir: "{app}"
;Source: "src\ide\FreeFem++-cs.exe"; DestDir: "{app}"
Source: "src\nw\ffglut.exe"; DestDir: "{app}"
Source: "src\medit\ffmedit.exe"; DestDir: "{app}"
;Source: "src\bin-win32\FreeFem++-nw.exe"; DestDir: "{app}"
Source: "src\bin-win32\bamg.exe"; DestDir: "{app}"
Source: "src\bin-win32\cvmsh2.exe"; DestDir: "{app}"
; Source: "src\bin-win32\drawbdmesh.exe"; DestDir: "{app}"
Source: "src\bin-win32\*.dll"; DestDir: "{app}"
Source: "plugin\seq\ff-c++"; DestDir: "{app}"
Source: "plugin\seq\ff-get-dep.awk"; DestDir: "{app}"
Source: "plugin\seq\WHERE_LIBRARY-config"; DestDir: "{app}"
Source: "plugin\seq\WHERE_LIBRARY"; DestDir: "{app}"
Source: "plugin\seq\WHERE_LIBRARY-download"; DestDir: "{app}"
Source: "plugin\seq\ff-pkg-download"; DestDir: "{app}"
Source: "plugin\seq\ff-get-dep"; DestDir: "{app}"

; Does not include FreeFem++-x11 which would need the Cygwin X-Server
; Does not include FreeFem++-glx which would need the Cygwin X-Server

; Examples
Source: "idp\*.idp"; DestDir: "{app}\idp"
Source: "idp\help\*.txt"; DestDir: "{app}\idp\help"
Source: "examples\misc\*.edp"; DestDir: "{app}\examples\misc"
Source: "examples\misc\torture.msh"; DestDir: "{app}\examples\misc"
Source: "examples\eigen\*.edp"; DestDir: "{app}\examples\eigen"
Source: "examples\tutorial\*.edp"; DestDir: "{app}\examples\tutorial"
Source: "examples\tutorial\aile.msh"; DestDir: "{app}\examples\tutorial"
Source: "examples\tutorial\xyf"; DestDir: "{app}\examples\tutorial"
Source: "examples\examples\*.edp"; DestDir: "{app}\examples\examples"
Source: "examples\plugin\*.edp"; DestDir: "{app}\examples\plugin"
Source: "examples\plugin\*.pgm"; DestDir: "{app}\examples\plugin"
Source: "examples\plugin\*.pts"; DestDir: "{app}\examples\plugin"
Source: "examples\plugin\cube.msh"; DestDir: "{app}\examples\plugin"
Source: "examples\plugin\g.gmesh"; DestDir: "{app}\examples\plugin"

Source: "plugin\seq\load.link"; DestDir: "{app}\plugin"
Source: "plugin\include-tmp\*"; DestDir: "{app}\include"
Source: "examples\3d\*.edp"; DestDir: "{app}\examples\3d"
Source: "examples\3d\dodecaedre01.mesh"; DestDir: "{app}\examples\3d"
Source: "examples\3d\lac-leman-v4.msh"; DestDir: "{app}\examples\3d"
Source: "examples\3dSurf\*.edp"; DestDir: "{app}\examples\3dSurf"
Source: "examples\3dSurf\plane.ply"; DestDir: "{app}\examples\3dSurf"
Source: "examples\3dCurve\*.edp"; DestDir: "{app}\examples\3dCurve"
; FreeVol (finite volumes)
Source: "examples\freevol\*.edp"; DestDir: "{app}\examples\freevol"
Source: "examples\freevol\freevol_advection_primal\*.edp"; DestDir: "{app}\examples\freevol\freevol_advection_primal"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_advection_primal\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_advection_primal"
Source: "examples\freevol\freevol_bbm_primal\*.edp"; DestDir: "{app}\examples\freevol\freevol_bbm_primal"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_bbm_primal\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_bbm_primal"
Source: "examples\freevol\freevol_bbm_primal\extra\*.edp"; DestDir: "{app}\examples\freevol\freevol_bbm_primal\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_bbm_primal\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_bbm_primal\extra"
Source: "examples\freevol\freevol_euler_primal\*.edp"; DestDir: "{app}\examples\freevol\freevol_euler_primal"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_euler_primal\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_euler_primal"
Source: "examples\freevol\freevol_euler_primal\extra\*.edp"; DestDir: "{app}\examples\freevol\freevol_euler_primal\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_euler_primal\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_euler_primal\extra"
Source: "examples\freevol\freevol_igd_primal\*.edp"; DestDir: "{app}\examples\freevol\freevol_igd_primal"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_igd_primal\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_igd_primal"
Source: "examples\freevol\freevol_igd_primal\extra\*.edp"; DestDir: "{app}\examples\freevol\freevol_igd_primal\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_igd_primal\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_igd_primal\extra"
Source: "examples\freevol\freevol_swtopo_primal\*.edp"; DestDir: "{app}\examples\freevol\freevol_swtopo_primal"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_swtopo_primal\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_swtopo_primal"
Source: "examples\freevol\freevol_swtopo_primal\*.idp"; DestDir: "{app}\examples\freevol\freevol_swtopo_primal"
Source: "examples\freevol\freevol_swtopo_primal\extra\*.edp"; DestDir: "{app}\examples\freevol\freevol_swtopo_primal\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol\freevol_swtopo_primal\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol\freevol_swtopo_primal\extra"
Source: "examples\freevol_dualmesh\*.edp"; DestDir: "{app}\examples\freevol_dualmesh"
Source: "examples\freevol_dualmesh\mesh-sing.msh"; DestDir: "{app}\examples\freevol_dualmesh"
Source: "examples\freevol_dualmesh\freevol_advection_dual\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_advection_dual"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_advection_dual\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_advection_dual"
Source: "examples\freevol_dualmesh\freevol_advection_dual\extra\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_advection_dual\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_advection_dual\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_advection_dual\extra"
Source: "examples\freevol_dualmesh\freevol_bbm_dual\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_bbm_dual"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_bbm_dual\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_bbm_dual"
Source: "examples\freevol_dualmesh\freevol_bbm_dual\extra\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_bbm_dual\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_bbm_dual\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_bbm_dual\extra"
Source: "examples\freevol_dualmesh\freevol_euler_dual\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_euler_dual"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_euler_dual\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_euler_dual"
Source: "examples\freevol_dualmesh\freevol_euler_dual\extra\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_euler_dual\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_euler_dual\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_euler_dual\extra"
Source: "examples\freevol_dualmesh\freevol_igd_dual\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_igd_dual"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_igd_dual\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_igd_dual"
Source: "examples\freevol_dualmesh\freevol_igd_dual\extra\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_igd_dual\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_igd_dual\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_igd_dual\extra"
Source: "examples\freevol_dualmesh\freevol_swtopo_dual\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_swtopo_dual"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_swtopo_dual\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_swtopo_dual"
Source: "examples\freevol_dualmesh\freevol_swtopo_dual\extra\*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_swtopo_dual\extra"; Excludes: "*_ddm*"
IFMPI Source: "examples\freevol_dualmesh\freevol_swtopo_dual\extra\*_ddm*.edp"; DestDir: "{app}\examples\freevol_dualmesh\freevol_swtopo_dual\extra"
IFMPI Source: "examples\mpi\ff*.txt"; DestDir: "{app}\examples\mpi"
IFMPI Source: "examples\mpi\*.edp"; DestDir: "{app}\examples\mpi"
IFMPI Source: "examples\mpi\chamonix_surf.meshb"; DestDir: "{app}\examples\mpi"
IFMPI Source: "examples\hpddm\*.edp"; DestDir: "{app}\examples\hpddm"
IFMPI Source: "examples\hpddm\DmeshRedistribute.idp"; DestDir: "{app}\examples\hpddm"
IFMPI Source: "examples\hpddm\circle.msh"; DestDir: "{app}\examples\hpddm"
IFMPI Source: "examples\hpddm\sphere.msh"; DestDir: "{app}\examples\hpddm"
IFMPI Source: "examples\hpddm\cube_5tets.cas"; DestDir: "{app}\examples\hpddm"
IFMPI Source: "examples\ffddm\*.edp"; DestDir: "{app}\examples\ffddm"
IFMPI Source: "examples\ffddm\Helmholtz_geophysics_rhs_pos.txt"; DestDir: "{app}\examples\ffddm"
IFMPI Source: "examples\bem\*.edp"; DestDir: "{app}\examples\bem"
;Source: "0ldUserReadMe.txt"; DestDir: "{app}\examples\load"
;Source: "0ldUserReadMe.txt"; DestDir: "{app}\examples\tutorial"
;Source: "0ldUserReadMe.txt"; DestDir: "{app}\examples\examples"
;Source: "0ldUserReadMe.txt"; DestDir: "{app}\examples\misc"
;Source: "0ldUserReadMe.txt"; DestDir: "{app}\examples\eigen"

;PETSc
#if DirExists("FFPETSC")
IFPETSC Source: "FFPETSC\*"; DestDir: "{app}\ff-petsc"; Flags: recursesubdirs
#endif
#if DirExists("D:\a\_temp\msys64\mingw64\ff-petsc\")
IFPETSC Source: "D:\a\_temp\msys64\mingw64\ff-petsc\*"; DestDir: "{app}\ff-petsc"; Flags: recursesubdirs
#endif

; Documentation files may need to be copied from another machine if
; Cygwin refuses to build them.

Source: "FreeFEM-documentation.pdf"; DestDir: "{app}"

; Icons for Windows can be created from a 32x32 image with icotool
; (Linux Debian unstable), or IrfanView (Windows, not very good
; results) or paint (Windows, save in .bmp then rename to .ico).

Source: "etc\logo\logo.ico"; DestDir: "{app}"

[Icons]

; Menu
Name: "{group}\FreeFem++"; Filename: "{app}\launchff++.exe"; IconFilename: "{app}\logo.ico"
;Name: "{group}\FreeFem++ GUI"; Filename: "{app}\FreeFem++-cs.exe"
Name: "{group}\PDF manual"; Filename: "{app}\FreeFEM-documentation.pdf"
Name: "{group}\Examples\Tutorial"; Filename: "{app}\examples\tutorial"
Name: "{group}\Examples\chapt3"; Filename: "{app}\examples\examples"
Name: "{group}\Examples\load"; Filename: "{app}\examples\plugin"
Name: "{group}\Examples\Main"; Filename: "{app}\examples\misc"
Name: "{group}\Examples\Eigenvalues"; Filename: "{app}\examples\eigen"
Name: "{group}\Examples\3d"; Filename: "{app}\examples\3d"
Name: "{group}\Examples\3dSurf"; Filename: "{app}\examples\3dSurf"
Name: "{group}\Examples\3dCurve"; Filename: "{app}\examples\3dCurve"
Name: "{group}\Examples\FreeVol"; Filename: "{app}\examples\freevol"
Name: "{group}\Examples\FreeVol dual"; Filename: "{app}\examples\freevol_dualmesh"
IFMPI Name: "{group}\Examples\mpi"; Filename: "{app}\examples\mpi"
IFMPI Name: "{group}\Examples\hpddm"; Filename: "{app}\examples\hpddm"
IFMPI Name: "{group}\Examples\ffddm"; Filename: "{app}\examples\ffddm"
IFMPI Name: "{group}\Examples\bem"; Filename: "{app}\examples\bem"

Name: "{group}\Uninstall FreeFem++ VERSION"; Filename: "{uninstallexe}"

; Desktop
Name: "{userdesktop}\FreeFem++ VERSION"; Filename: "{app}\launchff++.exe"; IconFilename: "{app}\logo.ico"
;Name: "{userdesktop}\FreeFem++ VERSION GUI"; Filename: "{app}\FreeFem++-cs.exe"
Name: "{userdesktop}\FreeFem++ VERSION Examples"; Filename: "{group}\Examples"


[Registry]

; Link .edp file extension to FreeFem++
Root: HKCR; Subkey: ".edp"; ValueType: string; ValueName: ""; ValueData: "FreeFemVERSIONScript"; Flags: uninsdeletevalue
Root: HKCR; Subkey: "FreeFemVERSIONScript"; ValueType: string; ValueName: ""; ValueData: "FreeFem++ Script"; Flags: uninsdeletekey
Root: HKCR; Subkey: "FreeFemVERSIONScript\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\logo.ico"
Root: HKCR; Subkey: "FreeFemVERSIONScript\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\launchff++.exe"" ""%1"""


[Tasks]
Name: modifypath; Description: &Add application directory to your system path (if missing you can have trouble with on-the-fly graphic ) ; Flags:  checkedonce
; unchecked

[Code]
const
	ModPathName = 'modifypath';
	ModPathType = 'system';

function ModPathDir(): TArrayOfString;
begin
	setArrayLength(Result, 1)
	Result[0] := ExpandConstant('{app}');
end;
#include "bin\modpath.iss"
