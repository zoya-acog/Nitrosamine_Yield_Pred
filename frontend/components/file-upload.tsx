
// "use client"

// import type React from "react"
// import { useCallback, useState, useEffect } from "react"
// import { Upload, FileText, AlertCircle } from "lucide-react"
// import { cn } from "@/lib/utils"
// import { Button } from "@/components/ui/button"

// interface FileUploadProps {
//   onFileUpload: (file: File | { file: File; groundTruthMap?: Map<string, string> }, step?: 'step1' | 'step3') => void
//   selectedModel?: string
//   currentStep?: 'step1' | 'step3' // Add currentStep prop
// }

// export function FileUpload({ onFileUpload, selectedModel, currentStep }: FileUploadProps) {
//   const [dragActive, setDragActive] = useState(false)
//   const [error, setError] = useState<string | null>(null)
//   const [selectedFile, setSelectedFile] = useState<File | null>(null)

//   // Reset when model changes
//   useEffect(() => {
//     setSelectedFile(null)
//     setError(null)
//   }, [selectedModel])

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
//     [onFileUpload, selectedModel]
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
//     [onFileUpload, selectedModel]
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
//     const fileText = await file.text()
//     const lines = fileText.trim().split('\n')
//     const header = lines[0].split(',').map(h => h.trim())
//     const smilesIndex = header.indexOf('SMILES')
//     const groundTruthIndex = header.indexOf('Ground-truth')
//     const pkaIndex = header.indexOf('pKa_25') // Check for pKa_25 column

//     if (smilesIndex !== -1 && groundTruthIndex !== -1) {
//       groundTruthMap = new Map<string, string>()
//       for (let i = 1; i < lines.length; i++) {
//         const row = lines[i].split(',').map(cell => cell.trim())
//         const smile = row[smilesIndex]
//         const groundTruth = row[groundTruthIndex]
//         if (smile && groundTruth) {
//           groundTruthMap.set(smile, groundTruth)
//         }
//       }
//     }

//     // Determine the step for rule-based model based on pKa_25 column presence
//     let step: 'step1' | 'step3' | undefined = undefined
//     if (selectedModel === "rule-based") {
//       step = pkaIndex !== -1 ? 'step3' : 'step1'
//     }
    
//     onFileUpload(groundTruthMap ? { file, groundTruthMap } : file, step)
//   }

//   const handleTrySample = async () => {
//     if (selectedFile) {
//       setSelectedFile(null)
//       onFileUpload(null as any) // Clear uploaded data
//       return
//     }

//     let csvContent: string
//     let fileName: string
    
//     const response = await fetch("/sampleFile.csv")
//     if (!response.ok) throw new Error("Failed to fetch sample CSV")
//     csvContent = await response.text()
//     fileName = "sampleFile.csv"

//     const blob = new Blob([csvContent], { type: "text/csv" })
//     const file = new File([blob], fileName, { type: "text/csv" })

//     if (validateFile(file)) {
//       setSelectedFile(file)
//       processFile(file)
//     }
//   }

//   const getHelpText = () => {
//       if (selectedModel === "rule-based") {
//         return (
//           <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//             CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">SMILES</code>.{" "}
//             <code className="bg-gray-100 px-1 rounded">pKa_25</code> (optional for Step 3)
//           </p>
//         )
//       }
//       return (
//         <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//           CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
//           <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
//           <code className="bg-gray-100 px-1 rounded">Ground-truth</code> (optional)
//         </p>
//       )
//   }

//   return (
//     <div className="space-y-2">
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
//             link.href = "/sampleFile.csv"
//             link.download = "sampleFile.csv"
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
//           selectedFile ? "bg-green-50 border-green-300" : ""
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

// // Keep the original file upload component for the GAT model
// const OriginalFileUpload = ({ onFileUpload, selectedModel }: FileUploadProps) => {
//     const [dragActive, setDragActive] = useState(false)
//     const [error, setError] = useState<string | null>(null)
//     const [selectedFile, setSelectedFile] = useState<File | null>(null)

//     // Reset when model changes
//     useEffect(() => {
//       setSelectedFile(null)
//       setError(null)
//     }, [selectedModel])
  
//     const validateFile = (file: File): boolean => {
//       if (!file.name.endsWith(".csv") && file.type !== "text/csv" && file.type !== "application/vnd.ms-excel") {
//         setError("Please upload a CSV file")
//         return false
//       }
//       if (file.size > 10 * 1024 * 1024) {
//         setError("File size exceeds 10MB limit")
//         return false
//       }
//       setError(null)
//       return true
//     }
  
//     const handleDrag = useCallback((e: React.DragEvent<HTMLDivElement>) => {
//       e.preventDefault()
//       e.stopPropagation()
//       if (e.type === "dragenter" || e.type === "dragover") {
//         setDragActive(true)
//       } else if (e.type === "dragleave") {
//         setDragActive(false)
//       }
//     }, [])
  
//     const handleDrop = useCallback(
//       (e: React.DragEvent<HTMLDivElement>) => {
//         e.preventDefault()
//         e.stopPropagation()
//         setDragActive(false)
//         if (e.dataTransfer.files && e.dataTransfer.files[0]) {
//           const file = e.dataTransfer.files[0]
//           if (validateFile(file)) {
//             setSelectedFile(file)
//             processFile(file)
//           }
//         }
//       },
//       [onFileUpload, selectedModel]
//     )
  
//     const handleChange = useCallback(
//       (e: React.ChangeEvent<HTMLInputElement>) => {
//         e.preventDefault()
//         if (e.target.files && e.target.files[0]) {
//           const file = e.target.files[0]
//           if (validateFile(file)) {
//             setSelectedFile(file)
//             processFile(file)
//           }
//         }
//       },
//       [onFileUpload, selectedModel]
//     )
  
//     const handleClick = () => {
//       const input = document.createElement("input")
//       input.type = "file"
//       input.accept = ".csv"
//       input.onchange = (e) => handleChange(e as unknown as React.ChangeEvent<HTMLInputElement>)
//       input.click()
//     }
  
//     const processFile = async (file: File) => {
//       let groundTruthMap: Map<string, string> | undefined = undefined
//       const fileText = await file.text()
//       const lines = fileText.trim().split('\n')
//       const header = lines[0].split(',').map(h => h.trim())
//       const smilesIndex = header.indexOf('SMILES')
//       const groundTruthIndex = header.indexOf('Ground-truth')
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
//       onFileUpload(groundTruthMap ? { file, groundTruthMap } : file)
//     }
  
//     const handleTrySample = async () => {
//       if (selectedFile) {
//         setSelectedFile(null)
//         onFileUpload(null as any)
//         return
//       }
  
//       let csvContent: string
//       let fileName: string
      
//       const response = await fetch("/sampleFile.csv")
//       if (!response.ok) throw new Error("Failed to fetch sample CSV")
//       csvContent = await response.text()
//       fileName = "sampleFile.csv"
  
//       const blob = new Blob([csvContent], { type: "text/csv" })
//       const file = new File([blob], fileName, { type: "text/csv" })
  
//       if (validateFile(file)) {
//         setSelectedFile(file)
//         processFile(file)
//       }
//     }
  
//     const getHelpText = () => {
//         return (
//           <p className="text-xs text-gray-500 text-center leading-snug mt-2">
//             CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
//             <code className="bg-gray-100 px-1 rounded">Ground-truth</code> (optional)
//           </p>
//         )
//     }
  
//     return (
//       <div className="space-y-2">
//         <div className="flex">
//           <Button
//             onClick={handleTrySample}
//             className="w-1/2 mb-2 mr-2 bg-green-100 hover:bg-green-200 text-black text-xs"
//           >
//             {selectedFile ? "Remove Sample" : "Try Sample"}
//           </Button>
//           <Button
//             onClick={() => {
//               const link = document.createElement("a")
//               link.href = "/sampleFile.csv"
//               link.download = "sampleFile.csv"
//               document.body.appendChild(link)
//               link.click()
//               document.body.removeChild(link)
//             }}
//             className="w-1/2 mb-2 ml-2 bg-blue-100 hover:bg-blue-200 text-black text-xs"
//           >
//             Download Sample
//           </Button>
//         </div>
//         <div
//           className={cn(
//             "border-2 border-dashed rounded-lg p-6 text-center cursor-pointer transition-colors",
//             dragActive ? "border-blue-500 bg-blue-50" : "border-gray-300 hover:border-gray-400",
//             selectedFile ? "bg-green-50 border-green-300" : ""
//           )}
//           onDragEnter={handleDrag}
//           onDragLeave={handleDrag}
//           onDragOver={handleDrag}
//           onDrop={handleDrop}
//           onClick={handleClick}
//         >
//           <div className="flex flex-col items-center gap-2">
//             {selectedFile ? (
//               <>
//                 <FileText className="h-8 w-8 text-green-500" />
//                 <p className="text-sm font-medium text-green-700">{selectedFile.name}</p>
//                 <p className="text-xs text-gray-500">Click to replace or drag another file</p>
//               </>
//             ) : (
//               <>
//                 <Upload className="h-8 w-8 text-gray-400" />
//                 <p className="text-sm font-medium text-gray-700">
//                   {dragActive ? "Drop the CSV file here" : "Click to upload or drag CSV file"}
//                 </p>
//                 {getHelpText()}
//               </>
//             )}
//           </div>
//         </div>
  
//         {error && (
//           <div className="flex items-center gap-2 text-sm text-red-600">
//             <AlertCircle className="h-4 w-4" />
//             {error}
//           </div>
//         )}
//       </div>
//     )
//   }




"use client"

import type React from "react"
import { useCallback, useState, useEffect } from "react"
import { Upload, FileText, AlertCircle, CheckCircle } from "lucide-react"
import { cn } from "@/lib/utils"
import { Button } from "@/components/ui/button"
import { Card, CardContent, CardHeader, CardTitle } from "@/components/ui/card"

interface FileUploadProps {
  onFileUpload: (file: File | { file: File; groundTruthMap?: Map<string, string> }, step?: 'step1' | 'step3') => void
  selectedModel?: string
}

const StepUpload = ({ title, onUpload, uploadedFile, helpText, isActive, isCompleted }: { title: string, onUpload: (file: File) => void, uploadedFile: File | null, helpText: React.ReactNode, isActive: boolean, isCompleted: boolean }) => {
  const [dragActive, setDragActive] = useState(false)
  const [error, setError] = useState<string | null>(null)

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
          onUpload(file)
        }
      }
    },
    [onUpload]
  )

  const handleChange = useCallback(
    (e: React.ChangeEvent<HTMLInputElement>) => {
      e.preventDefault()
      if (e.target.files && e.target.files[0]) {
        const file = e.target.files[0]
        if (validateFile(file)) {
          onUpload(file)
        }
      }
    },
    [onUpload]
  )

  const handleClick = () => {
    if (!isActive) return
    const input = document.createElement("input")
    input.type = "file"
    input.accept = ".csv"
    input.onchange = (e) => handleChange(e as unknown as React.ChangeEvent<HTMLInputElement>)
    input.click()
  }

  return (
    <Card className={cn(!isActive && "bg-gray-50", isCompleted && "border-green-500")}>
      <CardHeader className="p-2">
        <CardTitle className="flex items-center gap-2 text-sm">
          {isCompleted ? <CheckCircle className="h-4 w-4 text-green-500" /> : <div className={cn("h-4 w-4 rounded-full border-2", isActive ? "border-blue-500" : "border-gray-400")} />}
          {title}
        </CardTitle>
      </CardHeader>
      <CardContent className="p-2">
        <div
          className={cn(
            "border-2 border-dashed rounded-lg p-4 text-center transition-colors",
            isActive ? "cursor-pointer" : "cursor-not-allowed",
            dragActive ? "border-blue-500 bg-blue-50" : "border-gray-300",
            uploadedFile ? "bg-green-50 border-green-300" : "",
            isActive && "hover:border-gray-400"
          )}
          onDragEnter={handleDrag}
          onDragLeave={handleDrag}
          onDragOver={handleDrag}
          onDrop={handleDrop}
          onClick={handleClick}
        >
          <div className="flex flex-col items-center gap-1">
            {uploadedFile ? (
              <>
                <FileText className="h-6 w-6 text-green-500" />
                <p className="text-xs font-medium text-green-700">{uploadedFile.name}</p>
                {isActive && <p className="text-xs text-gray-500">Click to replace</p>}
              </>
            ) : (
              <>
                <Upload className="h-6 w-6 text-gray-400" />
                <p className="text-xs font-medium text-gray-700">
                  {dragActive ? "Drop CSV here" : "Click or drag to upload"}
                </p>
                {helpText}
              </>
            )}
          </div>
        </div>
        {error && (
          <div className="flex items-center gap-2 text-sm text-red-600 mt-2">
            <AlertCircle className="h-4 w-4" />
            {error}
          </div>
        )}
      </CardContent>
    </Card>
  )
}


export function FileUpload({ onFileUpload, selectedModel }: FileUploadProps) {
  const [step, setStep] = useState<'step1' | 'step2'>('step1')
  const [fileStep1, setFileStep1] = useState<File | null>(null)
  const [fileStep2, setFileStep2] = useState<File | null>(null)

  // Reset internal state when model changes to avoid stale uploads
  useEffect(() => {
    setStep('step1')
    setFileStep1(null)
    setFileStep2(null)
  }, [selectedModel])

  useEffect(() => {
    if (fileStep2) {
      processFile(fileStep2, 'step2');
    }
  }, [fileStep2]);

  const processFile = async (file: File, currentStep: 'step1' | 'step2') => {
    let groundTruthMap: Map<string, string> | undefined = undefined
    const fileText = await file.text()
    const lines = fileText.trim().split('\n')
    const header = lines[0].split(',').map(h => h.trim())
    const smilesIndex = header.indexOf('SMILES')
    const groundTruthIndex = header.indexOf('Ground-truth')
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
    onFileUpload(groundTruthMap ? { file, groundTruthMap } : file, currentStep === 'step1' ? 'step1' : 'step3')
  }

  const handleUploadStep1 = (file: File) => {
    setFileStep1(file)
    processFile(file, 'step1')
    setStep('step2')
  }

  const handleUploadStep2 = (file: File) => {
    setFileStep2(file)
  }
  
  const handleTrySample = async (sampleStep: 'step1' | 'step2') => {
    const response = await fetch("/sampleFile.csv");
    if (!response.ok) {
      // Handle error
      console.error("Failed to fetch sampleFile.csv");
      return;
    }
    const csvContent = await response.text();
    const fileName = "sampleFile.csv";

    const blob = new Blob([csvContent], { type: "text/csv" });
    const file = new File([blob], fileName, { type: "text/csv" });

    if (sampleStep === 'step1') {
        setFileStep1(file);
        processFile(file, 'step1');
        setStep('step2');
    } else {
        setFileStep2(file);
    }
  }

  const handleDownloadSample = (step: string) => {
    const link = document.createElement("a");
    link.href = "/sampleFile.csv";
    link.download = "sampleFile.csv";
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
  }


  if (selectedModel !== "rule-based") {
    // Render original file upload for GAT model
    return <OriginalFileUpload onFileUpload={onFileUpload} selectedModel={selectedModel} />
  }

  return (
    <div className="space-y-2">
        <div className="flex">
            <Button
              onClick={() => handleTrySample(step)}
              className="w-1/2 mb-2 mr-2 bg-green-100 hover:bg-green-200 text-black text-xs"
            >
              Try Sample 
            </Button>
            <Button
              onClick={() => handleDownloadSample(step)}
              className="w-1/2 mb-2 ml-2 bg-blue-100 hover:bg-blue-200 text-black text-xs"
            >
              Download Sample 
            </Button>
        </div>
      <StepUpload
        title="Step 1: Visualize"
        onUpload={handleUploadStep1}
        uploadedFile={fileStep1}
        helpText={
          <p className="text-xs text-gray-500 text-center leading-snug mt-1">
            Required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
            <code className="bg-gray-100 px-1 rounded">SMILES</code>
          </p>
        }
        isActive={step === 'step1'}
        isCompleted={!!fileStep1}
      />
      <div className="text-sm font-medium text-gray-600 mt-4">Step 2: Process with pKa</div>
      
    </div>
  )
}

// Keep the original file upload component for the GAT model
const OriginalFileUpload = ({ onFileUpload, selectedModel }: FileUploadProps) => {
    const [dragActive, setDragActive] = useState(false)
    const [error, setError] = useState<string | null>(null)
    const [selectedFile, setSelectedFile] = useState<File | null>(null)

    // Reset when model changes
    useEffect(() => {
      setSelectedFile(null)
      setError(null)
    }, [selectedModel])
  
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
      [onFileUpload, selectedModel]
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
      [onFileUpload, selectedModel]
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
      const fileText = await file.text()
      const lines = fileText.trim().split('\n')
      const header = lines[0].split(',').map(h => h.trim())
      const smilesIndex = header.indexOf('SMILES')
      const groundTruthIndex = header.indexOf('Ground-truth')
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
      
      const response = await fetch("/sampleFile.csv")
      if (!response.ok) throw new Error("Failed to fetch sample CSV")
      csvContent = await response.text()
      fileName = "sampleFile.csv"
  
      const blob = new Blob([csvContent], { type: "text/csv" })
      const file = new File([blob], fileName, { type: "text/csv" })
  
      if (validateFile(file)) {
        setSelectedFile(file)
        processFile(file)
      }
    }
  
    const getHelpText = () => {
        return (
          <p className="text-xs text-gray-500 text-center leading-snug mt-2">
            CSV columns required: <code className="bg-gray-100 px-1 rounded">Name</code>,{" "}
            <code className="bg-gray-100 px-1 rounded">SMILES</code>,{" "}
            <code className="bg-gray-100 px-1 rounded">Ground-truth</code> (optional)
          </p>
        )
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
              const link = document.createElement("a")
              link.href = "/sampleFile.csv"
              link.download = "sampleFile.csv"
              document.body.appendChild(link)
              link.click()
              document.body.removeChild(link)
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
            selectedFile ? "bg-green-50 border-green-300" : ""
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