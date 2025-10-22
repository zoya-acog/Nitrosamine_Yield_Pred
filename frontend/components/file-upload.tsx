


"use client"

import type React from "react"
import { useCallback, useState } from "react"
import { Upload, FileText, AlertCircle } from "lucide-react"
import { cn } from "@/lib/utils"
import { Button } from "@/components/ui/button"

interface FileUploadProps {
  onFileUpload: (file: File | { file: File; groundTruthMap?: Map<string, string> }) => void
  selectedModel?: string
}

export function FileUpload({ onFileUpload, selectedModel }: FileUploadProps) {
  const [dragActive, setDragActive] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const [selectedFile, setSelectedFile] = useState<File | null>(null)
  const [isSingleSMILES, setIsSingleSMILES] = useState(false)

  const validateFile = (file: File): boolean => {
    if (!file.name.endsWith(".csv") && file.type !== "text/csv" && file.type !== "application/vnd.ms-excel") {
      setError("Please upload a CSV file")
      return false
    }
    if (file.size > 10 * 1024 * 1024) {
      setError("File size exceeds 10MB limit")
      return false
    }
    setError(null)
    return true
  }

  const handleDrag = useCallback((e: React.DragEvent<HTMLDivElement>) => {
    e.preventDefault()
    e.stopPropagation()
    if (e.type === "dragenter" || e.type === "dragover") {
      setDragActive(true)
    } else if (e.type === "dragleave") {
      setDragActive(false)
    }
  }, [])

  const handleDrop = useCallback(
    (e: React.DragEvent<HTMLDivElement>) => {
      e.preventDefault()
      e.stopPropagation()
      setDragActive(false)
      if (e.dataTransfer.files && e.dataTransfer.files[0]) {
        const file = e.dataTransfer.files[0]
        if (validateFile(file)) {
          setSelectedFile(file)
          processFile(file)
        }
      }
    },
    [onFileUpload],
  )

  const handleChange = useCallback(
    (e: React.ChangeEvent<HTMLInputElement>) => {
      e.preventDefault()
      if (e.target.files && e.target.files[0]) {
        const file = e.target.files[0]
        if (validateFile(file)) {
          setSelectedFile(file)
          processFile(file)
        }
      }
    },
    [onFileUpload],
  )

  const handleClick = () => {
    const input = document.createElement("input")
    input.type = "file"
    input.accept = ".csv"
    input.onchange = (e) => handleChange(e as unknown as React.ChangeEvent<HTMLInputElement>)
    input.click()
  }

  const processFile = async (file: File) => {
    let groundTruthMap: Map<string, string> | undefined = undefined
    if (!isSingleSMILES && file) { // Only for Multiple SMILES
      const fileText = await file.text()
      const lines = fileText.trim().split('\n')
      const header = lines[0].split(',').map(h => h.trim())
      const smilesIndex = header.indexOf('SMILES')
      const groundTruthIndex = header.indexOf('Ground Truth')

      if (smilesIndex !== -1 && groundTruthIndex !== -1) {
        groundTruthMap = new Map<string, string>()
        for (let i = 1; i < lines.length; i++) {
          const row = lines[i].split(',').map(cell => cell.trim())
          const smile = row[smilesIndex]
          const groundTruth = row[groundTruthIndex]
          if (smile && groundTruth) {
            groundTruthMap.set(smile, groundTruth)
          }
        }
      }
    }
    onFileUpload(groundTruthMap ? { file, groundTruthMap } : file)
  }

  const handleTrySample = async () => {
    if (selectedFile) {
      setSelectedFile(null)
      onFileUpload(null as any)
      return
    }

    let csvContent: string
    let fileName: string
    let groundTruthMap: Map<string, string> | undefined = undefined

    if (isSingleSMILES) {
      if (selectedModel === "rule-based") {
        csvContent = `Name,SMILES,Likelihood,pKa_25\nAcetohexamide,CC(=O)c1ccc(cc1)S(=O)(=O)NC(=O)NC2CCCCC2,-6,6`
        fileName = "sampleFile.csv"
      } else if (selectedModel === "gat") {
        csvContent = `Name,SMILES\nAntipyrine,CN1N(C(=O)C=C1C)c2ccccc2`
        fileName = "sampleFile.csv"
      } else {
        setError("Please select a model (rule-based or gat) to try a sample")
        return
      }
    } else {
      try {
        const sampleFilePath = "/sampleFile.csv"
        const response = await fetch(sampleFilePath)
        if (!response.ok) throw new Error("Failed to fetch sample CSV")
        csvContent = await response.text()
        fileName = sampleFilePath.split("/").pop() || "Sample_file.csv"

        // Parse Ground Truth only for Multiple SMILES
        if (!isSingleSMILES) {
          const lines = csvContent.trim().split('\n')
          const header = lines[0].split(',').map(h => h.trim())
          const smilesIndex = header.indexOf('SMILES')
          const groundTruthIndex = header.indexOf('Ground Truth')

          if (smilesIndex !== -1 && groundTruthIndex !== -1) {
            groundTruthMap = new Map<string, string>()
            for (let i = 1; i < lines.length; i++) {
              const row = lines[i].split(',').map(cell => cell.trim())
              const smile = row[smilesIndex]
              const groundTruth = row[groundTruthIndex]
              if (smile && groundTruth) {
                groundTruthMap.set(smile, groundTruth)
              }
            }
          }
        }
      } catch (err) {
        setError("Error loading sample CSV from public folder")
        return
      }
    }

    const blob = new Blob([csvContent], { type: "text/csv" })
    const file = new File([blob], fileName, { type: "text/csv" })

    if (validateFile(file)) {
      setSelectedFile(file)
      onFileUpload(groundTruthMap ? { file, groundTruthMap } : file)
    }
  }

  const getHelpText = () => {
    if (selectedModel === "rule-based") {
      return (
        <p className="text-xs text-gray-500 text-center leading-snug mt-2">
          CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
          <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
          <code className="bg-gray-100 px-1 rounded">pKa at 25 °C</code>,{" "}
          <code className="bg-gray-100 px-1 rounded">Ground Truth</code> (optional for Multiple SMILES)
        </p>
      )
    } else if (selectedModel === "gat") {
      return (
        <p className="text-xs text-gray-500 text-center leading-snug mt-2">
          CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
          <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
          <code className="bg-gray-100 px-1 rounded">Ground Truth</code> (optional for Multiple SMILES)
        </p>
      )
    } else {
      return (
        <p className="text-xs text-gray-500 text-center leading-snug mt-2">
          For <span className="font-semibold">Knowledge-based model</span>: <code>Name</code>,{" "}
          <code>SMILES</code>, <code>pKa at 25 °C</code>, <code>Ground Truth</code> (optional for Multiple SMILES)
          <br />
          For <span className="font-semibold">GAT model</span>: <code>Name</code>, <code>SMILES</code>,{" "}
          <code>Ground Truth</code> (optional for Multiple SMILES)
        </p>
      )
    }
  }

  return (
    <div className="space-y-2">
      <div className="flex">
      <Button
        onClick={handleTrySample}
        className="w-1/2 mb-2 mr-2 bg-green-100 hover:bg-green-200 text-black text-xs"
      >
        {selectedFile ? "Remove Sample" : "Try Sample"}
      </Button>
      <Button
        onClick={() => {
          const link = document.createElement("a");
          link.href = "/sampleFile.csv";
          link.download = "sampleFile.csv";
          document.body.appendChild(link);
          link.click();
          document.body.removeChild(link);
        }}
        className="w-1/2 mb-2 ml-2 bg-blue-100 hover:bg-blue-200 text-black text-xs"
      >
        Download Sample
      </Button>
      </div>
      <div
        className={cn(
          "border-2 border-dashed rounded-lg p-6 text-center cursor-pointer transition-colors",
          dragActive ? "border-blue-500 bg-blue-50" : "border-gray-300 hover:border-gray-400",
          selectedFile ? "bg-green-50 border-green-300" : "",
        )}
        onDragEnter={handleDrag}
        onDragLeave={handleDrag}
        onDragOver={handleDrag}
        onDrop={handleDrop}
        onClick={handleClick}
      >
        <div className="flex flex-col items-center gap-2">
          {selectedFile ? (
            <>
              <FileText className="h-8 w-8 text-green-500" />
              <p className="text-sm font-medium text-green-700">{selectedFile.name}</p>
              <p className="text-xs text-gray-500">Click to replace or drag another file</p>
            </>
          ) : (
            <>
              <Upload className="h-8 w-8 text-gray-400" />
              <p className="text-sm font-medium text-gray-700">
                {dragActive ? "Drop the CSV file here" : "Click to upload or drag CSV file"}
              </p>
              {getHelpText()}
            </>
          )}
        </div>
      </div>

      {error && (
        <div className="flex items-center gap-2 text-sm text-red-600">
          <AlertCircle className="h-4 w-4" />
          {error}
        </div>
      )}
    </div>
  )
}




// "use client"

// import type React from "react"
// import { useCallback, useState } from "react"
// import { Upload, FileText, AlertCircle } from "lucide-react"
// import { cn } from "@/lib/utils"
// import { Button } from "@/components/ui/button"

// interface FileUploadProps {
//   onFileUpload: (file: File | { file: File; groundTruthMap?: Map<string, string> }, step: 'step1' | 'step3') => void
//   selectedModel?: string
// }

// export function FileUpload({ onFileUpload, selectedModel }: FileUploadProps) {
//   const [dragActive, setDragActive] = useState(false)
//   const [error, setError] = useState<string | null>(null)
//   const [selectedFile, setSelectedFile] = useState<File | null>(null)
//   const [isSingleSMILES, setIsSingleSMILES] = useState(false)
//   const [step, setStep] = useState<'step1' | 'step3'>('step1') // Default to Step 1

//   const validateFile = (file: File): boolean => {
//     if (!file.name.endsWith(".csv") && file.type !== "text/csv" && file.type !== "application/vnd.ms-excel") {
//       setError("Please upload a CSV file")
//       return false
//     }
//     if (file.size > 10 * 1024 * 1024) {
//       setError("File size exceeds 10MB limit")
//       return false
//     }
//     setError(null)
//     return true
//   }

//   const handleDrag = useCallback((e: React.DragEvent<HTMLDivElement>) => {
//     e.preventDefault()
//     e.stopPropagation()
//     if (e.type === "dragenter" || e.type === "dragover") {
//       setDragActive(true)
//     } else if (e.type === "dragleave") {
//       setDragActive(false)
//     }
//   }, [])

//   const handleDrop = useCallback(
//     (e: React.DragEvent<HTMLDivElement>) => {
//       e.preventDefault()
//       e.stopPropagation()
//       setDragActive(false)
//       if (e.dataTransfer.files && e.dataTransfer.files[0]) {
//         const file = e.dataTransfer.files[0]
//         if (validateFile(file)) {
//           setSelectedFile(file)
//           processFile(file)
//         }
//       }
//     },
//     [onFileUpload, step],
//   )

//   const handleChange = useCallback(
//     (e: React.ChangeEvent<HTMLInputElement>) => {
//       e.preventDefault()
//       if (e.target.files && e.target.files[0]) {
//         const file = e.target.files[0]
//         if (validateFile(file)) {
//           setSelectedFile(file)
//           processFile(file)
//         }
//       }
//     },
//     [onFileUpload, step],
//   )

//   const handleClick = () => {
//     const input = document.createElement("input")
//     input.type = "file"
//     input.accept = ".csv"
//     input.onchange = (e) => handleChange(e as unknown as React.ChangeEvent<HTMLInputElement>)
//     input.click()
//   }

//   const processFile = async (file: File) => {
//     let groundTruthMap: Map<string, string> | undefined = undefined
//     if (!isSingleSMILES && file) {
//       const fileText = await file.text()
//       const lines = fileText.trim().split('\n')
//       const header = lines[0].split(',').map(h => h.trim())
//       const smilesIndex = header.indexOf('SMILES')
//       const groundTruthIndex = header.indexOf('Ground-truth') // Match Step 1 column name
//       if (smilesIndex !== -1 && groundTruthIndex !== -1) {
//         groundTruthMap = new Map<string, string>()
//         for (let i = 1; i < lines.length; i++) {
//           const row = lines[i].split(',').map(cell => cell.trim())
//           const smile = row[smilesIndex]
//           const groundTruth = row[groundTruthIndex]
//           if (smile && groundTruth) {
//             groundTruthMap.set(smile, groundTruth)
//           }
//         }
//       }
//     }
//     onFileUpload(groundTruthMap ? { file, groundTruthMap } : file, step)
//   }

//   const handleTrySample = async () => {
//     if (selectedFile) {
//       setSelectedFile(null)
//       onFileUpload(null as any, step)
//       return
//     }

//     let csvContent: string
//     let fileName: string
//     let groundTruthMap: Map<string, string> | undefined = undefined

//     if (isSingleSMILES) {
//       if (selectedModel === "rule-based" && step === "step1") {
//         csvContent = `Name,SMILES,Ground-truth\nMol1,CCN(CC)c1ccccc1,True\nMol2,CN(C)C,False`
//         fileName = "sample_step1.csv"
//       } else if (selectedModel === "rule-based" && step === "step3") {
//         csvContent = `Name,SMILES,Ground-truth,Nitrogen_Index,Secondary_Nitrogen_Index,Tertiary_Nitrogen_Index,molecule_image_base64,pKa_25\nMol1,CCN(CC)c1ccccc1,True,2,,2,<base64_string>,9.8\nMol2,CN(C)C,False,1,,1,<base64_string>,10.2`
//         fileName = "sample_step3.csv"
//       } else if (selectedModel === "gat") {
//         csvContent = `Name,SMILES\nAntipyrine,CN1N(C(=O)C=C1C)c2ccccc2`
//         fileName = "sample_gat.csv"
//       } else {
//         setError("Please select a model (rule-based or gat) to try a sample")
//         return
//       }
//     } else {
//       try {
//         const sampleFilePath = step === "step1" ? "/sample_step1.csv" : "/sample_step3.csv"
//         const response = await fetch(sampleFilePath)
//         if (!response.ok) throw new Error("Failed to fetch sample CSV")
//         csvContent = await response.text()
//         fileName = sampleFilePath.split("/").pop() || "sample_file.csv"

//         if (!isSingleSMILES) {
//           const lines = csvContent.trim().split('\n')
//           const header = lines[0].split(',').map(h => h.trim())
//           const smilesIndex = header.indexOf('SMILES')
//           const groundTruthIndex = header.indexOf('Ground-truth')
//           if (smilesIndex !== -1 && groundTruthIndex !== -1) {
//             groundTruthMap = new Map<string, string>()
//             for (let i = 1; i < lines.length; i++) {
//               const row = lines[i].split(',').map(cell => cell.trim())
//               const smile = row[smilesIndex]
//               const groundTruth = row[groundTruthIndex]
//               if (smile && groundTruth) {
//                 groundTruthMap.set(smile, groundTruth)
//               }
//             }
//           }
//         }
//       } catch (err) {
//         setError("Error loading sample CSV from public folder")
//         return
//       }
//     }

//     const blob = new Blob([csvContent], { type: "text/csv" })
//     const file = new File([blob], fileName, { type: "text/csv" })

//     if (validateFile(file)) {
//       setSelectedFile(file)
//       onFileUpload(groundTruthMap ? { file, groundTruthMap } : file, step)
//     }
//   }

//   const getHelpText = () => {
//     if (selectedModel === "rule-based") {
//       if (step === "step1") {
//         return (
//           <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//             CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">Ground-truth</code> (optional)
//           </p>
//         )
//       } else {
//         return (
//           <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//             CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">pKa_25</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">Ground-truth</code> (optional)
//           </p>
//         )
//       }
//     } else if (selectedModel === "gat") {
//       return (
//         <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//           CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
//           <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
//           <code className="bg-gray-100 px-1 rounded">Ground-truth</code> (optional)
//         </p>
//       )
//     } else {
//       return (
//         <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//           For <span className="font-semibold">Step 1 (Visualize)</span>: <code>Name</code>,{" "}
//           <code>SMILES</code>, <code>Ground-truth</code> (optional)
//           <br />
//           For <span className="font-semibold">Step 3 (Process)</span>: <code>Name</code>,{" "}
//           <code>SMILES</code>, <code>pKa_25</code>, <code>Ground-truth</code> (optional)
//           <br />
//           For <span className="font-semibold">GAT model</span>: <code>Name</code>, <code>SMILES</code>,{" "}
//           <code>Ground-truth</code> (optional)
//         </p>
//       )
//     }
//   }

//   return (
//     <div className="space-y-2">
//       <div className="flex">
//         <Button
//           onClick={() => setStep('step1')}
//           className={cn(
//             "w-1/2 mb-2 mr-2 text-xs",
//             step === 'step1' ? "bg-blue-500 text-white" : "bg-blue-100 hover:bg-blue-200 text-black"
//           )}
//         >
//           Step 1: Visualize
//         </Button>
//         <Button
//           onClick={() => setStep('step3')}
//           className={cn(
//             "w-1/2 mb-2 ml-2 text-xs",
//             step === 'step3' ? "bg-blue-500 text-white" : "bg-blue-100 hover:bg-blue-200 text-black"
//           )}
//         >
//           Step 3: Process
//         </Button>
//       </div>
//       <div className="flex">
//         <Button
//           onClick={handleTrySample}
//           className="w-1/2 mb-2 mr-2 bg-green-100 hover:bg-green-200 text-black text-xs"
//         >
//           {selectedFile ? "Remove Sample" : "Try Sample"}
//         </Button>
//         <Button
//           onClick={() => {
//             const link = document.createElement("a")
//             link.href = step === "step1" ? "/sample_step1.csv" : "/sample_step3.csv"
//             link.download = step === "step1" ? "sample_step1.csv" : "sample_step3.csv"
//             document.body.appendChild(link)
//             link.click()
//             document.body.removeChild(link)
//           }}
//           className="w-1/2 mb-2 ml-2 bg-blue-100 hover:bg-blue-200 text-black text-xs"
//         >
//           Download Sample
//         </Button>
//       </div>
//       <div
//         className={cn(
//           "border-2 border-dashed rounded-lg p-6 text-center cursor-pointer transition-colors",
//           dragActive ? "border-blue-500 bg-blue-50" : "border-gray-300 hover:border-gray-400",
//           selectedFile ? "bg-green-50 border-green-300" : "",
//         )}
//         onDragEnter={handleDrag}
//         onDragLeave={handleDrag}
//         onDragOver={handleDrag}
//         onDrop={handleDrop}
//         onClick={handleClick}
//       >
//         <div className="flex flex-col items-center gap-2">
//           {selectedFile ? (
//             <>
//               <FileText className="h-8 w-8 text-green-500" />
//               <p className="text-sm font-medium text-green-700">{selectedFile.name}</p>
//               <p className="text-xs text-gray-500">Click to replace or drag another file</p>
//             </>
//           ) : (
//             <>
//               <Upload className="h-8 w-8 text-gray-400" />
//               <p className="text-sm font-medium text-gray-700">
//                 {dragActive ? "Drop the CSV file here" : "Click to upload or drag CSV file"}
//               </p>
//               {getHelpText()}
//             </>
//           )}
//         </div>
//       </div>

//       {error && (
//         <div className="flex items-center gap-2 text-sm text-red-600">
//           <AlertCircle className="h-4 w-4" />
//           {error}
//         </div>
//       )}
//     </div>
//   )
// }