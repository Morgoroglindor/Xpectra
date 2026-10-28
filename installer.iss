; Inno Setup script - builds UVViewer_Setup.exe (a normal Windows installer wizard).
; Compiled by BUILD_INSTALLER.bat after PyInstaller has produced dist\UVViewer\.
#define AppName "UV viewer"
; the version comes from version.py (BUILD_INSTALLER.bat passes /DAppVersion=...); this is only the fallback
#ifndef AppVersion
#define AppVersion "0.2.0"
#endif
#define AppExe "UVViewer.exe"

[Setup]
AppId={{9C41D2E7-5B3A-4F60-8E1D-2A7B6C9F4E85}
AppName={#AppName}
AppVersion={#AppVersion}
DefaultDirName={autopf}\UVViewer
DefaultGroupName=UV viewer
UninstallDisplayIcon={app}\{#AppExe}
SetupIconFile=uvviewer.ico
OutputDir=installer_output
OutputBaseFilename=UVViewer_Setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
ArchitecturesInstallIn64BitMode=x64compatible
; installs for the current user without asking for an administrator password (the user can still choose "all users")
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
DisableProgramGroupPage=yes
ChangesAssociations=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
#ifndef NOPT
Name: "ptbr"; MessagesFile: "compiler:Languages\BrazilianPortuguese.isl"
#endif

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"
Name: "assoc"; Description: "Open Cary .DSW / .BSW files with UV viewer when double-clicked"; GroupDescription: "File types:"

[Files]
Source: "dist\UVViewer\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "README.txt"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\UV viewer"; Filename: "{app}\{#AppExe}"
Name: "{autodesktop}\UV viewer"; Filename: "{app}\{#AppExe}"; Tasks: desktopicon

[Registry]
Root: HKA; Subkey: "Software\Classes\.dsw\OpenWithProgids"; ValueType: string; ValueName: "UVViewer.dsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\UVViewer.dsw"; ValueType: string; ValueData: "Cary WinUV scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\UVViewer.dsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\UVViewer.dsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.bsw\OpenWithProgids"; ValueType: string; ValueName: "UVViewer.bsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\UVViewer.bsw"; ValueType: string; ValueData: "Cary WinUV baseline file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\UVViewer.bsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\UVViewer.bsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc

[Run]
Filename: "{app}\{#AppExe}"; Description: "Start UV viewer now"; Flags: nowait postinstall skipifsilent
