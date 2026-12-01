$ErrorActionPreference = "Stop"

python "$PSScriptRoot\obj_to_feb.py" `
  --fat "$PSScriptRoot\inputs\subcutaneous_fat.obj" `
  --parenchyma "$PSScriptRoot\inputs\parenchyma.obj" `
  --roi "$PSScriptRoot\inputs\roi_segment.obj" `
  --output-dir "$PSScriptRoot\outputs" `
  --stem "breast-obj-test" `
  --target 4.0

