// "use client"

// import { useState, useEffect } from "react"
// import { Card, CardContent, CardDescription, CardHeader, CardTitle } from "@/components/ui/card"
// import { Tabs, TabsContent, TabsList, TabsTrigger } from "@/components/ui/tabs"
// import { Button } from "@/components/ui/button"
// import { Select, SelectContent, SelectItem, SelectTrigger, SelectValue } from "@/components/ui/select"
// import { Input } from "@/components/ui/input"
// import { Label } from "@/components/ui/label"
// import { Upload, Play, Download, Info } from "lucide-react"
// import { Alert, AlertDescription } from "@/components/ui/alert"
// import { DataTable } from "@/components/data-table"
// import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip"
// import { FileUpload } from "@/components/file-upload"
// import Header from "@/components/header"
// import Papa from "papaparse"

// export default function ChemicalPipelinePage() {
//   const [selectedModel, setSelectedModel] = useState<string>("rule-based")
//   const [uploadedData, setUploadedData] = useState<{ file: File; groundTruthMap?: Map<string, string> } | File | null>(null)
//   const [singleSmiles, setSingleSmiles] = useState<string>("")
//   const [singleName, setSingleName] = useState<string>("")
//   const [singlePka, setSinglePka] = useState<string>("")
//   const [activeTab, setActiveTab] = useState<string>("single-smiles")
//   const [step, setStep] = useState<"step1" | "step3">("step1") // Only used for rule-based
//   const [isProcessing, setIsProcessing] = useState(false)
//   const [results, setResults] = useState<any[] | null>(null)
//   const [pkaValues, setPkaValues] = useState<Record<string, number>>({})
//   const [hasGroundTruthColumn, setHasGroundTruthColumn] = useState<boolean>(true)
//   const [error, setError] = useState<string>("")
//   const [isClient, setIsClient] = useState(false)
//   const [isSampleLoaded, setIsSampleLoaded] = useState(false)

//   useEffect(() => {
//     setIsClient(true)
//   }, [])

//   useEffect(() => {
//     console.log("=== RESULTS STATE CHANGED ===")
//     console.log("Results:", results)
//     console.log("Results type:", typeof results)
//     console.log("Results is array:", Array.isArray(results))
//     console.log("Results length:", results?.length)
//     if (results && results.length > 0) {
//       console.log("First result item:", results[0])
//     }
//     console.log("=============================")
//   }, [results])

//   const handlePkaChange = (newPkaValues: Record<string, number>) => {
//     setPkaValues(newPkaValues)
//   }

//   const handleFileUpload = (fileOrData: File | { file: File; groundTruthMap?: Map<string, string> }, selectedStep?: "step1" | "step3") => {
//     setUploadedData(fileOrData)
//     if (selectedModel === "rule-based" && selectedStep) {
//       setStep(selectedStep)
//     }
//     setError("")
//     setResults(null)
//     console.log("File or data uploaded:", fileOrData instanceof File ? fileOrData.name : "with groundTruthMap", "Step:", selectedStep || "none (gat)")
//   }

//   const handleTabChange = (value: string) => {
//     setActiveTab(value)
//     setError("")
//     setResults(null)
    
//     if (value === "single-smiles") {
//       setUploadedData(null)
//     } else if (value === "file-upload") {
//       setSingleSmiles("")
//       setSingleName("")
//       setSinglePka("")
//       setIsSampleLoaded(false)
//     }
//     console.log("Tab switched to:", value)
//   }

//   const handleModelChange = (value: string) => {
//     setSelectedModel(value)
//     setSingleSmiles("")
//     setSingleName("")
//     setSinglePka("")
//     setUploadedData(null)
//     setError("")
//     setResults(null)
//     setIsSampleLoaded(false)
//     setStep("step1") // Reset to Step 1 for rule-based
//   }

//   const handleTrySample = () => {
//     if (isSampleLoaded) {
//       setSingleName("")
//       setSingleSmiles("")
//       setSinglePka("")
//       setIsSampleLoaded(false)
//     } else {
//       if (selectedModel === "rule-based") {
//         if (step === "step1") {
//           setSingleName("Mol1")
//           setSingleSmiles("CCN(CC)c1ccccc1")
//           setSinglePka("")
//           setIsSampleLoaded(true)
//         } else {
//           setSingleName("Mol1")
//           setSingleSmiles("CCN(CC)c1ccccc1")
//           setSinglePka("9.8")
//           setIsSampleLoaded(true)
//         }
//       } else if (selectedModel === "gat") {
//         setSingleName("Antipyrine")
//         setSingleSmiles("CN1N(C(=O)C=C1C)c2ccccc2")
//         setSinglePka("")
//         setIsSampleLoaded(true)
//       }
//     }
//   }

//   const validateSingleInputs = () => {
//     if (selectedModel === "rule-based") {
//       if (step === "step1") {
//         return singleName.trim() && singleSmiles.trim()
//       } else {
//         return singleName.trim() && singleSmiles.trim() && singlePka.trim()
//       }
//     } else if (selectedModel === "gat") {
//       return singleName.trim() && singleSmiles.trim()
//     }
//     return false
//   }

//   const handleProcess = async () => {
//     if (activeTab === "file-upload" && !uploadedData) {
//       setError("Please select a file before processing.")
//       return
//     }
    
//     if (activeTab === "single-smiles" && !validateSingleInputs()) {
//       const requiredFields = selectedModel === "rule-based" 
//         ? step === "step1" 
//           ? "name and SMILES string" 
//           : "name, SMILES string, and pKa value" 
//         : "name and SMILES string"
//       setError(`Please enter ${requiredFields} before processing.`)
//       return
//     }

//     console.log("=== STARTING PROCESS ===")
//     console.log("Active tab:", activeTab)
//     console.log("Step:", selectedModel === "rule-based" ? step : "none (gat)")
//     console.log("File:", uploadedData instanceof File ? uploadedData.name : uploadedData && 'file' in uploadedData ? uploadedData.file.name : "none")
//     console.log("SMILES:", singleSmiles)
//     console.log("Name:", singleName)
//     console.log("pKa:", singlePka)
//     console.log("Model:", selectedModel)

//     setIsProcessing(true)
//     setError("")
//     setResults(null)

//     try {
//       const formData = new FormData()
//       const isSubmittingStep2 = selectedModel === "rule-based" && step === "step1" && results && activeTab === "file-upload"

//             if (activeTab === "file-upload") {

//               if (isSubmittingStep2) {

//                 const csvData = Papa.unparse(

//                   results.map(row => ({

//                     Name: row.Name,

//                     SMILES: row.SMILES,

//                     Nitrogen_Index: row.Nitrogen_Index,

//                     pKa_25: pkaValues[`${row.SMILES}_${row.Nitrogen_Index}`] || 9, // Default to 9 if not set

//                   }))

//                 )

//                 const blob = new Blob([csvData], { type: "text/csv" })

//                 formData.append("file", blob, "step2_input.csv")

//                 setStep("step3") // Move to step 3 after submitting pKa

//               } else if (uploadedData instanceof File) {

//                 formData.append("file", uploadedData)

//                 console.log("Sending file:", uploadedData.name)

//               } else if (uploadedData && 'file' in uploadedData) {

//                 formData.append("file", uploadedData.file)

//                 console.log("Sending file with groundTruthMap:", uploadedData.file.name)

//               }

//             } else { // Single SMILES

//               let csvData = ""

//               if (selectedModel === "rule-based") {

//                 if (step === "step1") {

//                   csvData = "Name,SMILES\n" + `"${singleName}","${singleSmiles}"`

//                 } else { // step === "step3"

//                   csvData = "Name,SMILES,pKa_25\n" + `"${singleName}","${singleSmiles}","${singlePka}"`

//                 }

//               } else { // GAT model

//                 csvData = "Name,SMILES\n" + `"${singleName}","${singleSmiles}"`

//               }

//               console.log("Generated CSV data:", csvData)

//               const blob = new Blob([csvData], { type: "text/csv" })

//               formData.append("file", blob, "input_data.csv")

//               console.log("Sending single SMILES as CSV blob")

//             }

            

//             // Determine API endpoint

//             let apiEndpoint = "/api/process"

//             if (selectedModel === "rule-based" && step === "step1" && !isSubmittingStep2) {

//               apiEndpoint = "/api/visualize"

//             }

      

//             if (selectedModel === "gat" || (selectedModel === "rule-based" && (step === "step3" || isSubmittingStep2))) {

//                                 formData.append("model", selectedModel)
//                                 formData.append("step", step) // Add step to formData
              
//                               }
      

//             console.log(`Sending request to ${apiEndpoint}`)

            

//             const response = await fetch(apiEndpoint, {

//               method: "POST",

//               body: formData,

//             })

      

//             console.log("=== API RESPONSE ===")

//             console.log("Response status:", response.status)

//             console.log("Response ok:", response.ok)

            

//             const result = await response.json()

            

//             console.log("=== PARSED RESULT ===")

//             console.log("Full result object:", result)

//             console.log("Result type:", typeof result)

//             console.log("Result.success:", result.success)

//             console.log("Result.data:", result.data)

//             console.log("Result.data type:", typeof result.data)

//             console.log("Result.data is array:", Array.isArray(result.data))

//             console.log("Result.data length:", result.data?.length)

//             console.log("Result.hasGroundTruthColumn:", result.hasGroundTruthColumn)

            

//             if (result.data && Array.isArray(result.data) && result.data.length > 0) {

//               console.log("First data item:", result.data[0])

//               console.log("First data item keys:", Object.keys(result.data[0] || {}))

//             }

//             console.log("===================")

      

//             if (!response.ok) {

//               throw new Error(result.error || `HTTP error! status: ${response.status}`)

//             }

      

//                         if (result.success && result.data) {

      

//                           const parseNumerics = (data: any[]) => {

      

//                             return data.map(row => {

      

//                               const newRow: { [key: string]: any } = {}

      

//                               for (const key in row) {

      

//                                 const value = row[key]

      

//                                 const lowerKey = key.toLowerCase()

      

//                                 if (lowerKey.includes('structure') || lowerKey.includes('smile') || lowerKey.includes('base64') || lowerKey.includes('image')) {

      

//                                   newRow[key] = value

      

//                                 } else if (typeof value === 'string' && !isNaN(parseFloat(value)) && isFinite(value as any)) {

      

//                                   newRow[key] = parseFloat(value)

      

//                                 } else {

      

//                                   newRow[key] = value

      

//                                 }

      

//                               }

      

//                               return newRow

      

//                             })

      

//                           }

      

                  

      

//                           let parsedData = parseNumerics(result.data)

      

                  

      

//                           console.log("Before merge parsedData:", parsedData)

      

                  

      

//                           if (activeTab === "file-upload" && uploadedData && 'groundTruthMap' in uploadedData && uploadedData.groundTruthMap) {

      

//                             parsedData = parsedData.map(row => {

      

//                               const smiles = row.SMILES?.trim()

      

//                               const groundTruth = uploadedData.groundTruthMap?.get(smiles) || row['Ground-truth']

      

//                               console.log("SMILES from response:", smiles)

      

//                               console.log("Ground-truth from map:", groundTruth)

      

//                               return {

      

//                                 ...row,

      

//                                 'Ground-truth': groundTruth,

      

//                               }

      

//                             })

      

//                           }

      

                  

      

//                           console.log("After merge parsedData:", parsedData)

      

                  

      

//                           setResults(parsedData)

      

//                           setHasGroundTruthColumn(result.hasGroundTruthColumn || false)

      

            

      

//                           // If rule-based step1 was successful for single SMILES, move to step3

      

//                           if (selectedModel === "rule-based" && step === "step1" && activeTab === "single-smiles") {

      

//                             setStep("step3")

      

//                           }

      

            

      

//                         } else {

      

//                           console.error("API response indicates failure:", result)

      

//                           throw new Error(result.error || "Processing failed - no data returned")

      

//                         }

//           } catch (err: any) {

//             console.error("=== PROCESS ERROR ===", err)

//             setError(err.message || "Error processing file. Please try again.")

//           } finally {

//             setIsProcessing(false)

//             console.log("=== PROCESS COMPLETE ===")

//           }

//         }

      

//         const downloadResults = () => {

//           if (!results) {

//             console.log("No results to download")

//             return

//           }

      

//           console.log("Downloading results:", results)

          

//           try {

//             const csvContent = Papa.unparse(results)

//             const blob = new Blob([csvContent], { type: "text/csv" })

//             const url = URL.createObjectURL(blob)

//             const a = document.createElement("a")

//             a.href = url

//             a.download = selectedModel === "rule-based" && step === "step1" ? "visualization_results.csv" : "processed_results.csv"

//             a.click()

//             URL.revokeObjectURL(url)

//             console.log("Download initiated")

//           } catch (error) {

//             console.error("Error creating download:", error)

//             setError("Error creating download file")

//           }

//         }

      

//         return (

//           <div className="h-screen flex flex-col bg-gradient-to-br from-blue-50 to-indigo-100">

//             <Header />

//             <div className="flex-grow w-full px-8 py-4 mt-12 mb-8">

//               <div className="h-full grid grid-cols-1 lg:grid-cols-4 gap-8 mt-4">

//                 <div className="lg:col-span-1">

//                   <Card className="h-full">

//                     <CardHeader>

//                       <CardTitle className="flex items-center gap-2">

//                         <Upload className="h-5 w-5" />

//                         Input

//                       </CardTitle>

//                     </CardHeader>

//                     <CardContent className="space-y-6">

//                       <div>

//                         <div className="flex items-center gap-2 mb-1">

//                           <Label htmlFor="model">Select method</Label>

//                           <TooltipProvider>

//                             <Tooltip>

//                               <TooltipTrigger asChild>

//                                 <Button variant="outline" className="p-1 h-auto rounded-full">

//                                   <Info className="h-3 w-3" />

//                                 </Button>

//                               </TooltipTrigger>

//                               <TooltipContent

//                                 side="bottom"

//                                 className="w-78 ml-8 max-w-xs p-3 text-center"

//                               >

//                                 <p>

//                                   <b>Knowledge based approach:</b> A cheminformatics-based method that assigns

//           scores to predefined rules, with the final score determining the likelihood

//           of a nitrogen atom being nitrosatable.                          </p>

//                                 <p className="mt-2">

//                                   <b>GAT model:</b> This model uses a Graph Attention Network (GAT) to predict

//           whether nitrogen atoms in a molecule (given as SMILES input) are nitrosatable.

//           It outputs node-level predictions with confidence scores for each nitrogen.

//         </p>

//                               </TooltipContent>

//                             </Tooltip>

//                           </TooltipProvider>

//                         </div>

//                         <Select value={selectedModel} onValueChange={handleModelChange}>

//                           <SelectTrigger className="mt-1">

//                             <SelectValue placeholder="Choose processing method" />

//                           </SelectTrigger>

//                           <SelectContent>

//                             <SelectItem value="rule-based">

//                               <div className="flex items-center gap-2">

//                                 Knowledge-based

//                               </div>

//                             </SelectItem>

//                             <SelectItem value="gat">

//                               <div className="flex items-center gap-2">

//                                 GAT (Graph Attention)

//                               </div>

//                             </SelectItem>

//                           </SelectContent>

//                         </Select>

//                       </div>

      

//                       <Tabs value={activeTab} onValueChange={handleTabChange} className="w-full">

//                         <TabsList className="grid w-full grid-cols-2">

//                           <TabsTrigger value="single-smiles">Single SMILES</TabsTrigger>

//                           <TabsTrigger value="file-upload">Multiple SMILES</TabsTrigger>

//                         </TabsList>

      

//                         <TabsContent value="single-smiles" className="space-y-4">

//                           <Button

//                             onClick={handleTrySample}

//                             className="w-full bg-green-100 hover:bg-green-200 text-black"

//                           >

//                             {isSampleLoaded ? "Clear Sample" : "Try Sample"}

//                           </Button>

                          

//                           <div>

//                             <Label htmlFor="name">Name</Label>

//                             <Input 

//                               id="name" 

//                               placeholder="Enter compound name" 

//                               className="mt-1"

//                               value={singleName}

//                               onChange={(e) => setSingleName(e.target.value)}

//                             />

//                           </div>

                          

//                           <div>

//                             <Label htmlFor="smiles">SMILES</Label>

//                             <Input 

//                               id="smiles" 

//                               placeholder="Enter SMILES string" 

//                               className="mt-1"

//                               value={singleSmiles}

//                               onChange={(e) => setSingleSmiles(e.target.value)}

//                             />

//                           </div>

      

//                           {selectedModel === "rule-based" && step === "step3" && (

//                             <div>

//                               <Label htmlFor="pka">pKa at 25 °C</Label>

//                               <Input 

//                                 id="pka" 

//                                 placeholder="Enter pKa value" 

//                                 className="mt-1"

//                                 value={singlePka}

//                                 onChange={(e) => setSinglePka(e.target.value)}

//                               />

//                             </div>

//                           )}

//                         </TabsContent>

      

//                         <TabsContent value="file-upload" className="space-y-4">

//                           <FileUpload onFileUpload={handleFileUpload} selectedModel={selectedModel} />

//                           {uploadedData && 'file' in uploadedData && (

//                             <div className="text-sm text-green-600">✓ File uploaded: {uploadedData.file.name}</div>

//                           )}

//                         </TabsContent>

//                       </Tabs>

      

//                       {error && (

//                         <Alert variant="destructive">

//                           <AlertDescription>{error}</AlertDescription>

//                         </Alert>

//                       )}

      

//                       <Button

//                         onClick={handleProcess}

//                         disabled={isProcessing || 

//                           (activeTab === "file-upload" && !uploadedData) ||

//                           (activeTab === "single-smiles" && !validateSingleInputs())}

//                         className="w-full"

//                       >

//                         {isProcessing ? (

//                           <>

//                             <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-white mr-2" />

//                             Processing...

//                           </>

//                         ) : (

//                           <>

//                             <Play className="h-4 w-4 mr-2" />

//                             {selectedModel === "rule-based" && step === "step1" && results ? "Submit" : "Process"}

//                           </>

//                         )}

//                       </Button>

//                     </CardContent>

//                   </Card>

//                 </div>

      

//                 <div className="lg:col-span-3">

//                   <Card className="h-full">

//                     <CardHeader>

//                     </CardHeader>

//                     <CardContent className="h-full mt-4">

//                       {results && Array.isArray(results) && results.length > 0 ? (

//                         <>

//                           <DataTable 

//                             data={results} 

//                             resultType={selectedModel === "rule-based" ? (step === "step1" ? "rule-based-step1" : "rule-based") : "gat"} 

//                             hasGroundTruthColumn={hasGroundTruthColumn}

//                             onPkaChange={handlePkaChange}

//                           />

                        

//                         </>

//                       ) : (

//                         <div className="flex items-center justify-center h-full text-gray-500">

//                           <div className="text-center">

//                             <Info className="h-12 w-12 mx-auto mb-4 opacity-50" />

//                             <p>

//                               {!selectedModel 

//                                 ? "Select a method to get started"

//                                 : selectedModel === "rule-based" && step === "step1"

//                                 ? "Upload a CSV file or enter single SMILES data to process"

//                                 : "Upload a CSV file or enter single SMILES data to process"

//                               }

//                             </p>

//                             {isProcessing && (

//                               <div className="mt-4">

//                                 <div className="animate-spin rounded-full h-8 w-8 border-b-2 border-blue-500 mx-auto"></div>

//                                 <p className="mt-2 text-sm">Processing your data...</p>

//                               </div>

//                             )}

//                           </div>

//                         </div>

//                       )}

//                     </CardContent>

//                   </Card>

//                 </div>

//               </div>

//             </div>

      

//           </div>

//         )

//       }




"use client"

import { useState, useEffect } from "react"
import { Card, CardContent, CardDescription, CardHeader, CardTitle } from "@/components/ui/card"
import { Tabs, TabsContent, TabsList, TabsTrigger } from "@/components/ui/tabs"
import { Button } from "@/components/ui/button"
import { Select, SelectContent, SelectItem, SelectTrigger, SelectValue } from "@/components/ui/select"
import { Input } from "@/components/ui/input"
import { Label } from "@/components/ui/label"
import { Upload, Play, Download, Info } from "lucide-react"
import { Alert, AlertDescription } from "@/components/ui/alert"
import { DataTable } from "@/components/data-table"
import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip"
import { FileUpload } from "@/components/file-upload"
import Header from "@/components/header"
import Papa from "papaparse"

export default function ChemicalPipelinePage() {
  const [selectedModel, setSelectedModel] = useState<string>("rule-based")
  const [uploadedData, setUploadedData] = useState<{ file: File; groundTruthMap?: Map<string, string> } | File | null>(null)
  const [singleSmiles, setSingleSmiles] = useState<string>("")
  const [singleName, setSingleName] = useState<string>("")
  const [singlePka, setSinglePka] = useState<string>("")
  const [activeTab, setActiveTab] = useState<string>("single-smiles")
  const [step, setStep] = useState<"step1" | "step3">("step1") // Only used for rule-based
  const [isProcessing, setIsProcessing] = useState(false)
  const [results, setResults] = useState<any[] | null>(null)
  const [pkaValues, setPkaValues] = useState<Record<string, number>>({})
  const [hasGroundTruthColumn, setHasGroundTruthColumn] = useState<boolean>(true)
  const [error, setError] = useState<string>("")
  const [isClient, setIsClient] = useState(false)
  const [isSampleLoaded, setIsSampleLoaded] = useState(false)

  useEffect(() => {
    setIsClient(true)
  }, [])

  useEffect(() => {
    console.log("=== RESULTS STATE CHANGED ===")
    console.log("Results:", results)
    console.log("Results type:", typeof results)
    console.log("Results is array:", Array.isArray(results))
    console.log("Results length:", results?.length)
    if (results && results.length > 0) {
      console.log("First result item:", results[0])
    }
    console.log("=============================")
  }, [results])

  const handlePkaChange = (newPkaValues: Record<string, number>) => {
    setPkaValues(newPkaValues)
  }

  const handleFileUpload = (fileOrData: File | { file: File; groundTruthMap?: Map<string, string> }, selectedStep?: "step1" | "step3") => {
    setUploadedData(fileOrData)
    if (selectedModel === "rule-based" && selectedStep) {
      setStep(selectedStep)
    }
    setError("")
    setResults(null)
    console.log("File or data uploaded:", fileOrData instanceof File ? fileOrData.name : "with groundTruthMap", "Step:", selectedStep || "none (gat)")
  }

  const handleTabChange = (value: string) => {
    setActiveTab(value)
    setError("")
    setResults(null)
    
    if (value === "single-smiles") {
      setUploadedData(null)
    } else if (value === "file-upload") {
      setSingleSmiles("")
      setSingleName("")
      setSinglePka("")
      setIsSampleLoaded(false)
    }
    console.log("Tab switched to:", value)
  }

  const handleModelChange = (value: string) => {
    setSelectedModel(value)
    setSingleSmiles("")
    setSingleName("")
    setSinglePka("")
    setUploadedData(null)
    setError("")
    setResults(null)
    setIsSampleLoaded(false)
    setStep("step1") // Reset to Step 1 for rule-based
  }

  const handleTrySample = () => {
    if (isSampleLoaded) {
      setSingleName("")
      setSingleSmiles("")
      setSinglePka("")
      setIsSampleLoaded(false)
    } else {
      if (selectedModel === "rule-based") {
        if (step === "step1") {
          setSingleName("Mol1")
          setSingleSmiles("CCN(CC)c1ccccc1")
          setSinglePka("")
          setIsSampleLoaded(true)
        } else {
          setSingleName("Mol1")
          setSingleSmiles("CCN(CC)c1ccccc1")
          setSinglePka("9.8")
          setIsSampleLoaded(true)
        }
      } else if (selectedModel === "gat") {
        setSingleName("Antipyrine")
        setSingleSmiles("CN1N(C(=O)C=C1C)c2ccccc2")
        setSinglePka("")
        setIsSampleLoaded(true)
      }
    }
  }

  const validateSingleInputs = () => {
    if (selectedModel === "rule-based") {
      if (step === "step1") {
        return singleName.trim() && singleSmiles.trim()
      } else {
        return singleName.trim() && singleSmiles.trim() && singlePka.trim()
      }
    } else if (selectedModel === "gat") {
      return singleName.trim() && singleSmiles.trim()
    }
    return false
  }

  const handleProcess = async () => {
    if (activeTab === "file-upload" && !uploadedData) {
      setError("Please select a file before processing.")
      return
    }
    
    if (activeTab === "single-smiles" && !validateSingleInputs()) {
      const requiredFields = selectedModel === "rule-based" 
        ? step === "step1" 
          ? "name and SMILES string" 
          : "name, SMILES string, and pKa value" 
        : "name and SMILES string"
      setError(`Please enter ${requiredFields} before processing.`)
      return
    }

    console.log("=== STARTING PROCESS ===")
    console.log("Active tab:", activeTab)
    console.log("Step:", selectedModel === "rule-based" ? step : "none (gat)")
    console.log("File:", uploadedData instanceof File ? uploadedData.name : uploadedData && 'file' in uploadedData ? uploadedData.file.name : "none")
    console.log("SMILES:", singleSmiles)
    console.log("Name:", singleName)
    console.log("pKa:", singlePka)
    console.log("Model:", selectedModel)

    setIsProcessing(true)
    setError("")
    setResults(null)

    try {
      const formData = new FormData()
      const isSubmittingStep2 = selectedModel === "rule-based" && step === "step1" && results && activeTab === "file-upload"

            if (activeTab === "file-upload") {

              if (isSubmittingStep2) {

                const csvData = Papa.unparse(

                  results.map(row => ({

                    Name: row.Name,

                    SMILES: row.SMILES,

                    Nitrogen_Index: row.Nitrogen_Index,

                    pKa_25: pkaValues[`${row.SMILES}_${row.Nitrogen_Index}`] || 9, // Default to 9 if not set

                  }))

                )

                const blob = new Blob([csvData], { type: "text/csv" })

                formData.append("file", blob, "step2_input.csv")

                setStep("step3") // Move to step 3 after submitting pKa

              } else if (uploadedData instanceof File) {

                formData.append("file", uploadedData)

                console.log("Sending file:", uploadedData.name)

              } else if (uploadedData && 'file' in uploadedData) {

                formData.append("file", uploadedData.file)

                console.log("Sending file with groundTruthMap:", uploadedData.file.name)

              }

            } else { // Single SMILES

              let csvData = ""

              if (selectedModel === "rule-based") {

                if (step === "step1") {

                  csvData = "Name,SMILES\n" + `"${singleName}","${singleSmiles}"`

                } else { // step === "step3"

                  csvData = "Name,SMILES,pKa_25\n" + `"${singleName}","${singleSmiles}","${singlePka}"`

                }

              } else { // GAT model

                csvData = "Name,SMILES\n" + `"${singleName}","${singleSmiles}"`

              }

              console.log("Generated CSV data:", csvData)

              const blob = new Blob([csvData], { type: "text/csv" })

              formData.append("file", blob, "input_data.csv")

              console.log("Sending single SMILES as CSV blob")

            }

            

            // Determine API endpoint

            let apiEndpoint = "/api/process"

            if (selectedModel === "rule-based" && step === "step1" && !isSubmittingStep2) {

              apiEndpoint = "/api/visualize"

            }

      

            if (selectedModel === "gat" || (selectedModel === "rule-based" && (step === "step3" || isSubmittingStep2))) {

              formData.append("model", selectedModel)

            }

      

            console.log(`Sending request to ${apiEndpoint}`)

            

            const response = await fetch(apiEndpoint, {

              method: "POST",

              body: formData,

            })

      

            console.log("=== API RESPONSE ===")

            console.log("Response status:", response.status)

            console.log("Response ok:", response.ok)

            

            const result = await response.json()

            

            console.log("=== PARSED RESULT ===")

            console.log("Full result object:", result)

            console.log("Result type:", typeof result)

            console.log("Result.success:", result.success)

            console.log("Result.data:", result.data)

            console.log("Result.data type:", typeof result.data)

            console.log("Result.data is array:", Array.isArray(result.data))

            console.log("Result.data length:", result.data?.length)

            console.log("Result.hasGroundTruthColumn:", result.hasGroundTruthColumn)

            

            if (result.data && Array.isArray(result.data) && result.data.length > 0) {

              console.log("First data item:", result.data[0])

              console.log("First data item keys:", Object.keys(result.data[0] || {}))

            }

            console.log("===================")

      

            if (!response.ok) {

              throw new Error(result.error || `HTTP error! status: ${response.status}`)

            }

      

            if (result.success && result.data) {

              const parseNumerics = (data: any[]) => {

                return data.map(row => {

                  const newRow: { [key: string]: any } = {}

                  for (const key in row) {

                    const value = row[key]

                    const lowerKey = key.toLowerCase()

                    if (lowerKey.includes('structure') || lowerKey.includes('smile') || lowerKey.includes('base64') || lowerKey.includes('image')) {

                      newRow[key] = value

                    } else if (typeof value === 'string' && !isNaN(parseFloat(value)) && isFinite(value as any)) {

                      newRow[key] = parseFloat(value)

                    } else {

                      newRow[key] = value

                    }

                  }

                  return newRow

                })

              }

      

              let parsedData = parseNumerics(result.data)

      

              console.log("Before merge parsedData:", parsedData)

      

              if (activeTab === "file-upload" && uploadedData && 'groundTruthMap' in uploadedData && uploadedData.groundTruthMap) {

                parsedData = parsedData.map(row => {

                  const smiles = row.SMILES?.trim()

                  const groundTruth = uploadedData.groundTruthMap?.get(smiles) || row['Ground-truth']

                  console.log("SMILES from response:", smiles)

                  console.log("Ground-truth from map:", groundTruth)

                  return {

                    ...row,

                    'Ground-truth': groundTruth,

                  }

                })

              }

      

              console.log("After merge parsedData:", parsedData)

      

              setResults(parsedData)

              setHasGroundTruthColumn(result.hasGroundTruthColumn || false)

            } else {

              console.error("API response indicates failure:", result)

              throw new Error(result.error || "Processing failed - no data returned")

            }

          } catch (err: any) {

            console.error("=== PROCESS ERROR ===", err)

            setError(err.message || "Error processing file. Please try again.")

          } finally {

            setIsProcessing(false)

            console.log("=== PROCESS COMPLETE ===")

          }

        }

      

        const downloadResults = () => {

          if (!results) {

            console.log("No results to download")

            return

          }

      

          console.log("Downloading results:", results)

          

          try {

            const csvContent = Papa.unparse(results)

            const blob = new Blob([csvContent], { type: "text/csv" })

            const url = URL.createObjectURL(blob)

            const a = document.createElement("a")

            a.href = url

            a.download = selectedModel === "rule-based" && step === "step1" ? "visualization_results.csv" : "processed_results.csv"

            a.click()

            URL.revokeObjectURL(url)

            console.log("Download initiated")

          } catch (error) {

            console.error("Error creating download:", error)

            setError("Error creating download file")

          }

        }

      

        return (

          <div className="h-screen flex flex-col bg-gradient-to-br from-blue-50 to-indigo-100">

            <Header />

            <div className="flex-grow w-full px-8 py-4 mt-12 mb-8">

              <div className="h-full grid grid-cols-1 lg:grid-cols-4 gap-8 mt-4">

                <div className="lg:col-span-1">

                  <Card className="h-full">

                    <CardHeader>

                      <CardTitle className="flex items-center gap-2">

                        <Upload className="h-5 w-5" />

                        Input

                      </CardTitle>

                    </CardHeader>

                    <CardContent className="space-y-6">

                      <div>

                        <div className="flex items-center gap-2 mb-1">

                          <Label htmlFor="model">Select method</Label>

                          <TooltipProvider>

                            <Tooltip>

                              <TooltipTrigger asChild>

                                <Button variant="outline" className="p-1 h-auto rounded-full">

                                  <Info className="h-3 w-3" />

                                </Button>

                              </TooltipTrigger>

                              <TooltipContent

                                side="bottom"

                                className="w-78 ml-8 max-w-xs p-3 text-center"

                              >

                                <p>

                                  <b>Knowledge based approach:</b> A cheminformatics-based method that assigns

          scores to predefined rules, with the final score determining the likelihood

          of a nitrogen atom being nitrosatable.                          </p>

                                <p className="mt-2">

                                  <b>GAT model:</b> This model uses a Graph Attention Network (GAT) to predict

          whether nitrogen atoms in a molecule (given as SMILES input) are nitrosatable.

          It outputs node-level predictions with confidence scores for each nitrogen.

        </p>

                              </TooltipContent>

                            </Tooltip>

                          </TooltipProvider>

                        </div>

                        <Select value={selectedModel} onValueChange={handleModelChange}>

                          <SelectTrigger className="mt-1">

                            <SelectValue placeholder="Choose processing method" />

                          </SelectTrigger>

                          <SelectContent>

                            <SelectItem value="rule-based">

                              <div className="flex items-center gap-2">

                                Knowledge-based

                              </div>

                            </SelectItem>

                            <SelectItem value="gat">

                              <div className="flex items-center gap-2">

                                GAT (Graph Attention)

                              </div>

                            </SelectItem>

                          </SelectContent>

                        </Select>

                      </div>

      

                      <Tabs value={activeTab} onValueChange={handleTabChange} className="w-full">

                        <TabsList className="grid w-full grid-cols-2">

                          <TabsTrigger value="single-smiles">Single SMILES</TabsTrigger>

                          <TabsTrigger value="file-upload">Multiple SMILES</TabsTrigger>

                        </TabsList>

      

                        <TabsContent value="single-smiles" className="space-y-4">

                          <Button

                            onClick={handleTrySample}

                            className="w-full bg-green-100 hover:bg-green-200 text-black"

                          >

                            {isSampleLoaded ? "Clear Sample" : "Try Sample"}

                          </Button>

                          

                          <div>

                            <Label htmlFor="name">Name</Label>

                            <Input 

                              id="name" 

                              placeholder="Enter compound name" 

                              className="mt-1"

                              value={singleName}

                              onChange={(e) => setSingleName(e.target.value)}

                            />

                          </div>

                          

                          <div>

                            <Label htmlFor="smiles">SMILES</Label>

                            <Input 

                              id="smiles" 

                              placeholder="Enter SMILES string" 

                              className="mt-1"

                              value={singleSmiles}

                              onChange={(e) => setSingleSmiles(e.target.value)}

                            />

                          </div>

      

                          {selectedModel === "rule-based" && step === "step3" && (

                            <div>

                              <Label htmlFor="pka">pKa at 25 °C</Label>

                              <Input 

                                id="pka" 

                                placeholder="Enter pKa value" 

                                className="mt-1"

                                value={singlePka}

                                onChange={(e) => setSinglePka(e.target.value)}

                              />

                            </div>

                          )}

                        </TabsContent>

      

                        <TabsContent value="file-upload" className="space-y-4">

                          <FileUpload onFileUpload={handleFileUpload} selectedModel={selectedModel} />

                          {uploadedData && 'file' in uploadedData && (

                            <div className="text-sm text-green-600">✓ File uploaded: {uploadedData.file.name}</div>

                          )}

                        </TabsContent>

                      </Tabs>

      

                      {error && (

                        <Alert variant="destructive">

                          <AlertDescription>{error}</AlertDescription>

                        </Alert>

                      )}

      

                      <Button

                        onClick={handleProcess}

                        disabled={isProcessing || 

                          (activeTab === "file-upload" && !uploadedData) ||

                          (activeTab === "single-smiles" && !validateSingleInputs())}

                        className="w-full"

                      >

                        {isProcessing ? (

                          <>

                            <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-white mr-2" />

                            Processing...

                          </>

                        ) : (

                          <>

                            <Play className="h-4 w-4 mr-2" />

                            {selectedModel === "rule-based" && step === "step1" && results ? "Submit" : "Process"}

                          </>

                        )}

                      </Button>

                    </CardContent>

                  </Card>

                </div>

      

                <div className="lg:col-span-3">

                  <Card className="h-full">

                    <CardHeader>

                    </CardHeader>

                    <CardContent className="h-full mt-4">

                      {results && Array.isArray(results) && results.length > 0 ? (

                        <>

                          <DataTable 

                            data={results} 

                            resultType={selectedModel === "rule-based" ? (step === "step1" ? "rule-based-step1" : "rule-based") : "gat"} 

                            hasGroundTruthColumn={hasGroundTruthColumn}

                            onPkaChange={handlePkaChange}

                          />

                        

                        </>

                      ) : (

                        <div className="flex items-center justify-center h-full text-gray-500">

                          <div className="text-center">

                            <Info className="h-12 w-12 mx-auto mb-4 opacity-50" />

                            <p>

                              {!selectedModel 

                                ? "Select a method to get started"

                                : selectedModel === "rule-based" && step === "step1"

                                ? "Upload a CSV file or enter single SMILES data to process"

                                : "Upload a CSV file or enter single SMILES data to process"

                              }

                            </p>

                            {isProcessing && (

                              <div className="mt-4">

                                <div className="animate-spin rounded-full h-8 w-8 border-b-2 border-blue-500 mx-auto"></div>

                                <p className="mt-2 text-sm">Processing your data...</p>

                              </div>

                            )}

                          </div>

                        </div>

                      )}

                    </CardContent>

                  </Card>

                </div>

              </div>

            </div>

      

          </div>

        )

      }





      
      