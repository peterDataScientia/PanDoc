#define MyAppName "PanDockLab"
#ifndef MyAppVersion
#define MyAppVersion "0.1.0"
#endif
#define MyAppExeName "PanDoc.exe"

[Setup]
AppId={{A91B9777-8E67-47BE-A712-7C23418C5275}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppPublisher=PanDockLab
DefaultDirName={localappdata}\Programs\PanDoc
DefaultGroupName=PanDockLab
OutputDir=..\dist-installer
OutputBaseFilename=PanDoc-Setup-Windows-x64
Compression=lzma2
SolidCompression=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequired=lowest
ChangesEnvironment=yes
WizardStyle=modern
SetupIconFile=vendor\pandocklab.ico
UninstallDisplayIcon={app}\{#MyAppExeName}

[Files]
Source: "..\dist\PanDoc\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\PanDockLab"; Filename: "{app}\{#MyAppExeName}"
Name: "{autodesktop}\PanDockLab"; Filename: "{app}\{#MyAppExeName}"; Tasks: desktopicon

[InstallDelete]
; Upgrade from the old PanDoc shortcut names, without touching project data.
Type: files; Name: "{userprograms}\\PanDoc\\PanDoc.lnk"
Type: dirifempty; Name: "{userprograms}\\PanDoc"
Type: files; Name: "{autodesktop}\\PanDoc.lnk"

[Tasks]
Name: desktopicon; Description: "Create a desktop shortcut"; GroupDescription: "Additional shortcuts:"

[Run]
Filename: "{app}\{#MyAppExeName}"; Description: "Launch PanDockLab"; Flags: nowait postinstall skipifsilent


[Code]
function RemoveAppPath(Value: String): String;
var
  Item, Rest: String;
  P: Integer;
begin
  Result := '';
  Rest := Value;
  while Rest <> '' do
  begin
    P := Pos(';', Rest);
    if P = 0 then
    begin
      Item := Rest;
      Rest := '';
    end
    else
    begin
      Item := Copy(Rest, 1, P - 1);
      Delete(Rest, 1, P);
    end;
    if CompareText(Trim(Item), ExpandConstant('{app}')) <> 0 then
    begin
      if Result <> '' then Result := Result + ';';
      Result := Result + Item;
    end;
  end;
end;

procedure CurStepChanged(CurStep: TSetupStep);
var
  OldPath, NewPath: String;
begin
  if CurStep = ssPostInstall then
  begin
    OldPath := '';
    RegQueryStringValue(HKCU, 'Environment', 'Path', OldPath);
    NewPath := RemoveAppPath(OldPath);
    if NewPath <> '' then NewPath := NewPath + ';';
    NewPath := NewPath + ExpandConstant('{app}');
    if not RegWriteExpandStringValue(HKCU, 'Environment', 'Path', NewPath) then
      RaiseException('Unable to register pandock on the user PATH.');
  end;
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  OldPath: String;
begin
  if CurUninstallStep = usPostUninstall then
    if RegQueryStringValue(HKCU, 'Environment', 'Path', OldPath) then
      RegWriteExpandStringValue(HKCU, 'Environment', 'Path', RemoveAppPath(OldPath));
end;
