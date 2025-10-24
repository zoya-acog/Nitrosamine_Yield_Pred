
"use client"

import { Switch } from "@/components/ui/switch"
import { Label } from "@/components/ui/label"

interface PkaToggleProps {
  value: number
  onChange: (newValue: number) => void
}

export function PkaToggle({ value, onChange }: PkaToggleProps) {
  const isYes = value === 10
  
  const handleToggle = () => {
    onChange(isYes ? 9 : 10)
  }

  return (
    <div className="flex items-center space-x-2">
      <Switch
        id="pka-toggle"
        checked={isYes}
        onCheckedChange={handleToggle}
      />
      <Label htmlFor="pka-toggle">{isYes ? "Yes" : "No"}</Label>
    </div>
  )
}
