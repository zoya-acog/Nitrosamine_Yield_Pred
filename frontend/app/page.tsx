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
// import { Badge } from "@/components/ui/badge"
// import { DataTable } from "@/components/data-table"
// // import { ResultsTable } from "@/components/ResultsTable"

// import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip"
// import { FileUpload } from "@/components/file-upload"
// import Header from "@/components/header"
// import Papa from "papaparse"

// export default function ChemicalPipelinePage() {
//   const [selectedModel, setSelectedModel] = useState<string>("")
//   const [uploadedFile, setUploadedFile] = useState<File | null>(null)
//   const [singleSmiles, setSingleSmiles] = useState<string>("")
//   const [activeTab, setActiveTab] = useState<string>("file-upload")
//   const [isProcessing, setIsProcessing] = useState(false)
//   const [results, setResults] = useState<any[] | null>(null)
//   const [error, setError] = useState<string>("")
//   const [isClient, setIsClient] = useState(false)

//   // Set isClient to true when component mounts
//   useEffect(() => {
//     setIsClient(true)
//   }, [])

//   // Debug results whenever they change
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

//   const handleFileUpload = (file: File) => {
//     setUploadedFile(file)
//     setError("")
//     setResults(null)
//     console.log("File uploaded:", file.name)
//   }

//   const handleTabChange = (value: string) => {
//     setActiveTab(value)
//     setError("")
//     setResults(null)
    
//     // Clear inputs when switching tabs
//     if (value === "single-smiles") {
//       setUploadedFile(null) // Clear file when switching to single SMILES
//     } else if (value === "file-upload") {
//       setSingleSmiles("") // Clear SMILES input when switching to file upload
//     }
    
//     console.log("Tab switched to:", value)
//   }

//   const handleProcess = async () => {
//     // Validate inputs based on active tab
//     if (activeTab === "file-upload" && (!uploadedFile || !selectedModel)) {
//       setError("Please select a file and model before processing.")
//       return
//     }
    
//     if (activeTab === "single-smiles" && (!singleSmiles.trim() || !selectedModel)) {
//       setError("Please enter a SMILES string and select a model before processing.")
//       return
//     }

//     console.log("=== STARTING PROCESS ===")
//     console.log("Active tab:", activeTab)
//     console.log("File:", uploadedFile?.name)
//     console.log("SMILES:", singleSmiles)
//     console.log("Model:", selectedModel)

//     setIsProcessing(true)
//     setError("")
//     setResults(null)

//     try {
//       const formData = new FormData()
      
//       if (activeTab === "file-upload") {
//         formData.append("file", uploadedFile!)
//       } else {
//         // For single SMILES, create a temporary CSV-like data
//         const csvData = "SMILES\n" + singleSmiles
//         const blob = new Blob([csvData], { type: "text/csv" })
//         formData.append("file", blob, "single_smiles.csv")
//       }
      
//       formData.append("model", selectedModel)

//       console.log("Sending request to /api/process")
      
//       const response = await fetch("/api/process", {
//         method: "POST",
//         body: formData,
//       })

//       console.log("=== API RESPONSE ===")
//       console.log("Response status:", response.status)
//       console.log("Response ok:", response.ok)
      
//       const result = await response.json()
      
//       console.log("=== PARSED RESULT ===")
//       console.log("Full result object:", result)
//       console.log("Result type:", typeof result)
//       console.log("Result.success:", result.success)
//       console.log("Result.data:", result.data)
//       console.log("Result.data type:", typeof result.data)
//       console.log("Result.data is array:", Array.isArray(result.data))
//       console.log("Result.data length:", result.data?.length)
      
//       if (result.data && Array.isArray(result.data) && result.data.length > 0) {
//         console.log("First data item:", result.data[0])
//         console.log("First data item keys:", Object.keys(result.data[0] || {}))
//       }
//       console.log("===================")

//       if (!response.ok) {
//         throw new Error(result.error || `HTTP error! status: ${response.status}`)
//       }

//       if (result.success && result.data) {
//         // A more robust function to parse numeric strings into numbers
//         const parseNumerics = (data: any[]) => {
//           return data.map(row => {
//             const newRow: { [key: string]: any } = {};
//             for (const key in row) {
//               const value = row[key];
//               // Skip parsing for columns that are expected to contain HTML
//               if (key.toLowerCase().includes('amine') || key.toLowerCase().includes('structure') || key.toLowerCase().includes('smile')) {
//                 newRow[key] = value;
//               } else if (typeof value === 'string' && !isNaN(parseFloat(value)) && isFinite(value as any)) {
//                 newRow[key] = parseFloat(value);
//               } else {
//                 newRow[key] = value;
//               }
//             }
//             return newRow;
//           });
//         };
        
//         const parsedData = parseNumerics(result.data);
//         setResults(parsedData);

//       } else {
//         console.error("API response indicates failure:", result)
//         throw new Error(result.error || "Processing failed - no data returned")
//       }
//     } catch (err: any) {
//       console.error("=== PROCESS ERROR ===", err)
//       setError(err.message || "Error processing file. Please try again.")
//     } finally {
//       setIsProcessing(false)
//       console.log("=== PROCESS COMPLETE ===")
//     }
//   }

//   const downloadResults = () => {
//     if (!results) {
//       console.log("No results to download")
//       return
//     }

//     console.log("Downloading results:", results)
    
//     try {
//       const csvContent = Papa.unparse(results)
//       const blob = new Blob([csvContent], { type: "text/csv" })
//       const url = URL.createObjectURL(blob)
//       const a = document.createElement("a")
//       a.href = url
//       a.download = "processed_results.csv"
//       a.click()
//       URL.revokeObjectURL(url)
//       console.log("Download initiated")
//     } catch (error) {
//       console.error("Error creating download:", error)
//       setError("Error creating download file")
//     }
//   }

//   // Show debug info in UI
//   const debugInfo = (
//     <div className="mt-4 p-4 bg-gray-100 rounded text-xs">
//       <div><strong>Debug Info:</strong></div>
//       <div>Results: {results ? `Array with ${results.length} items` : 'null'}</div>
//       <div>Results type: {typeof results}</div>
//       <div>Is processing: {isProcessing.toString()}</div>
//       <div>Error: {error || 'none'}</div>
//       <div>File: {uploadedFile?.name || 'none'}</div>
//       <div>Model: {selectedModel || 'none'}</div>
//     </div>
//   )

//   return (
//     <div className="min-h-screen bg-gradient-to-br from-blue-50 to-indigo-100">
//       <Header />
//       <div className="w-full px-8 py-8 pt-20">
//         <div className="grid grid-cols-1 lg:grid-cols-4 gap-8">
//           {/* Input Panel */}
//           <div className="lg:col-span-1">
//             <Card className="h-fit">
//               <CardHeader>
//                 <CardTitle className="flex items-center gap-2">
//                   <Upload className="h-5 w-5" />
//                   Input
//                 </CardTitle>
//               </CardHeader>
//               <CardContent className="space-y-6">
//                 <Tabs value={activeTab} onValueChange={handleTabChange} className="w-full">
//                   <TabsList className="grid w-full grid-cols-2">
//                     <TabsTrigger value="single-smiles">Single SMILES</TabsTrigger>
//                     <TabsTrigger value="file-upload">Multiple SMILES</TabsTrigger>
//                   </TabsList>

//                   <TabsContent value="single-smiles" className="space-y-4">
//                     <div>
//                       <Label htmlFor="smiles">SMILES</Label>
//                       <Input 
//                         id="smiles" 
//                         placeholder="Enter SMILES string" 
//                         className="mt-1"
//                         value={singleSmiles}
//                         onChange={(e) => setSingleSmiles(e.target.value)}
//                       />
//                     </div>
//                   </TabsContent>

//                   <TabsContent value="file-upload" className="space-y-4">
//                     <FileUpload onFileUpload={handleFileUpload} />
//                     {uploadedFile && (
//                       <div className="text-sm text-green-600">✓ File uploaded: {uploadedFile.name}</div>
//                     )}
//                   </TabsContent>
//                 </Tabs>

//                 <div>
//                   <div className="flex items-center gap-2 mb-1">
//                   <Label htmlFor="model">Select method</Label>
//                     <TooltipProvider>
//                       <Tooltip>
//                         <TooltipTrigger asChild>
//                           <Button variant="outline" className="p-1 h-auto rounded-full">
//                             <Info className="h-3 w-3" />
//                           </Button>
//                         </TooltipTrigger>
//                         <TooltipContent side="bottom" className="w-64 p-2 text-center">
//                           <p><b>Knowledge based approach:</b> rules are designed from experimental outcomes gives likelihood score of nitrosamination for given Nitrogen center</p>
//                           <p><b>GAT model:</b> Graph Attention Network based ML model trained over experimental data</p>
//                         </TooltipContent>
//                       </Tooltip>
//                     </TooltipProvider>
//                   </div>
//                   <Select value={selectedModel} onValueChange={setSelectedModel}>
//                     <SelectTrigger className="mt-1">
//                       <SelectValue placeholder="Choose processing method" />
//                     </SelectTrigger>
//                     <SelectContent>
//                       <SelectItem value="rule-based">
//                         <div className="flex items-center gap-2">
//                           Knowledge-based                         
//                         </div>
//                       </SelectItem>
//                       <SelectItem value="gat">
//                         <div className="flex items-center gap-2">
//                           GAT (Graph Attention)
//                         </div>
//                       </SelectItem>
//                     </SelectContent>
//                   </Select>
//                 </div>

//                 {error && (
//                   <Alert variant="destructive">
//                     <AlertDescription>{error}</AlertDescription>
//                   </Alert>
//                 )}

//                 <Button
//                   onClick={handleProcess}
//                   disabled={isProcessing || 
//                     (activeTab === "file-upload" && (!uploadedFile || !selectedModel)) ||
//                     (activeTab === "single-smiles" && (!singleSmiles.trim() || !selectedModel))
//                   }
//                   className="w-full"
//                 >
//                   {isProcessing ? (
//                     <>
//                       <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-white mr-2" />
//                       Processing...
//                     </>
//                   ) : (
//                     <>
//                       <Play className="h-4 w-4 mr-2" />
//                       Submit
//                     </>
//                   )}
//                 </Button>
//               </CardContent>
//             </Card>
//           </div>

//           {/* Results Panel */}
//           <div className="lg:col-span-3">
//             <Card className="h-fit">
//               <CardHeader>
//                 <CardTitle>Results</CardTitle>
//               </CardHeader>
//               <CardContent className="min-h-[600px]">
//                 {results && Array.isArray(results) && results.length > 0 ? (
//                   <DataTable data={results} resultType={selectedModel as 'rule-based' | 'gat' } />
//                 ) : (
//                   <div className="flex items-center justify-center h-64 text-gray-500">
//                     <div className="text-center">
//                       <Info className="h-12 w-12 mx-auto mb-4 opacity-50" />
//                       <p>Upload a CSV file and select a model to see results</p>
//                       {isProcessing && (
//                         <div className="mt-4">
//                           <div className="animate-spin rounded-full h-8 w-8 border-b-2 border-blue-500 mx-auto"></div>
//                           <p className="mt-2 text-sm">Processing your file...</p>
//                         </div>
//                       )}
//                     </div>
//                   </div>
//                 )}
//               </CardContent>
//             </Card>
//           </div>
//         </div>

//         {/* About Section */}
//         <Card className="mt-8">
//           {/* Keep your existing about section content */}
//         </Card>
//       </div>
//     </div>
//   )
// }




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
// import { Badge } from "@/components/ui/badge"
// import { DataTable } from "@/components/data-table"

// import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip"
// import { FileUpload } from "@/components/file-upload"
// import Header from "@/components/header"
// import Papa from "papaparse"

// export default function ChemicalPipelinePage() {
//   const [selectedModel, setSelectedModel] = useState<string>("rule-based")
//   const [uploadedFile, setUploadedFile] = useState<File | null>(null)
//   const [singleSmiles, setSingleSmiles] = useState<string>("")
//   const [singleName, setSingleName] = useState<string>("")
//   const [singlePka, setSinglePka] = useState<string>("")
//   const [activeTab, setActiveTab] = useState<string>("single-smiles")
//   const [isProcessing, setIsProcessing] = useState(false)
//   const [results, setResults] = useState<any[] | null>(null)
//   const [error, setError] = useState<string>("")
//   const [isClient, setIsClient] = useState(false)

//   // Set isClient to true when component mounts
//   useEffect(() => {
//     setIsClient(true)
//   }, [])

//   // Debug results whenever they change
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

//   const handleFileUpload = (file: File) => {
//     setUploadedFile(file)
//     setError("")
//     setResults(null)
//     console.log("File uploaded:", file.name)
//   }

//   const handleTabChange = (value: string) => {
//     setActiveTab(value)
//     setError("")
//     setResults(null)
    
//     // Clear inputs when switching tabs
//     if (value === "single-smiles") {
//       setUploadedFile(null) // Clear file when switching to single SMILES
//     } else if (value === "file-upload") {
//       setSingleSmiles("") // Clear SMILES input when switching to file upload
//       setSingleName("")
//       setSinglePka("")
//     }
    
//     console.log("Tab switched to:", value)
//   }

//   const handleModelChange = (value: string) => {
//     setSelectedModel(value)
//     // Clear all inputs when model changes
//     setSingleSmiles("")
//     setSingleName("")
//     setSinglePka("")
//     setUploadedFile(null)
//     setError("")
//     setResults(null)
//   }

//   const validateSingleInputs = () => {
//     if (selectedModel === "rule-based") {
//       return singleName.trim() && singleSmiles.trim() && singlePka.trim()
//     } else if (selectedModel === "gat") {
//       return singleName.trim() && singleSmiles.trim()
//     }
//     return false
//   }

//   const handleProcess = async () => {
//     // Validate inputs based on active tab
//     if (activeTab === "file-upload" && (!uploadedFile || !selectedModel)) {
//       setError("Please select a file and model before processing.")
//       return
//     }
    
//     if (activeTab === "single-smiles" && (!validateSingleInputs() || !selectedModel)) {
//       const requiredFields = selectedModel === "rule-based" 
//         ? "name, SMILES string, and pKa value" 
//         : "name and SMILES string"
//       setError(`Please enter ${requiredFields} and select a model before processing.`)
//       return
//     }

//     console.log("=== STARTING PROCESS ===")
//     console.log("Active tab:", activeTab)
//     console.log("File:", uploadedFile?.name)
//     console.log("SMILES:", singleSmiles)
//     console.log("Name:", singleName)
//     console.log("pKa:", singlePka)
//     console.log("Model:", selectedModel)

//     setIsProcessing(true)
//     setError("")
//     setResults(null)

//     try {
//       const formData = new FormData()
      
//       if (activeTab === "file-upload") {
//         formData.append("file", uploadedFile!)
//       } else {
//         // For single SMILES, create a temporary CSV-like data
//         let csvData = ""
//         if (selectedModel === "rule-based") {
//           csvData = "Name,SMILES,pKa_25\n" + `${singleName},${singleSmiles},${singlePka}`
//         } else {
//           csvData = "Name,SMILES\n" + `${singleName},${singleSmiles}`
//         }
//         const blob = new Blob([csvData], { type: "text/csv" })
//         formData.append("file", blob, "single_smiles.csv")
//       }
      
//       formData.append("model", selectedModel)

//       console.log("Sending request to /api/process")
      
//       const response = await fetch("/api/process", {
//         method: "POST",
//         body: formData,
//       })

//       console.log("=== API RESPONSE ===")
//       console.log("Response status:", response.status)
//       console.log("Response ok:", response.ok)
      
//       const result = await response.json()
      
//       console.log("=== PARSED RESULT ===")
//       console.log("Full result object:", result)
//       console.log("Result type:", typeof result)
//       console.log("Result.success:", result.success)
//       console.log("Result.data:", result.data)
//       console.log("Result.data type:", typeof result.data)
//       console.log("Result.data is array:", Array.isArray(result.data))
//       console.log("Result.data length:", result.data?.length)
      
//       if (result.data && Array.isArray(result.data) && result.data.length > 0) {
//         console.log("First data item:", result.data[0])
//         console.log("First data item keys:", Object.keys(result.data[0] || {}))
//       }
//       console.log("===================")

//       if (!response.ok) {
//         throw new Error(result.error || `HTTP error! status: ${response.status}`)
//       }

//       if (result.success && result.data) {
//         // A more robust function to parse numeric strings into numbers
//         const parseNumerics = (data: any[]) => {
//           return data.map(row => {
//             const newRow: { [key: string]: any } = {};
//             for (const key in row) {
//               const value = row[key];
//               // Skip parsing for columns that are expected to contain HTML
//               if (key.toLowerCase().includes('amine') || key.toLowerCase().includes('structure') || key.toLowerCase().includes('smile')) {
//                 newRow[key] = value;
//               } else if (typeof value === 'string' && !isNaN(parseFloat(value)) && isFinite(value as any)) {
//                 newRow[key] = parseFloat(value);
//               } else {
//                 newRow[key] = value;
//               }
//             }
//             return newRow;
//           });
//         };
        
//         const parsedData = parseNumerics(result.data);
//         setResults(parsedData);

//       } else {
//         console.error("API response indicates failure:", result)
//         throw new Error(result.error || "Processing failed - no data returned")
//       }
//     } catch (err: any) {
//       console.error("=== PROCESS ERROR ===", err)
//       setError(err.message || "Error processing file. Please try again.")
//     } finally {
//       setIsProcessing(false)
//       console.log("=== PROCESS COMPLETE ===")
//     }
//   }

//   const downloadResults = () => {
//     if (!results) {
//       console.log("No results to download")
//       return
//     }

//     console.log("Downloading results:", results)
    
//     try {
//       const csvContent = Papa.unparse(results)
//       const blob = new Blob([csvContent], { type: "text/csv" })
//       const url = URL.createObjectURL(blob)
//       const a = document.createElement("a")
//       a.href = url
//       a.download = "processed_results.csv"
//       a.click()
//       URL.revokeObjectURL(url)
//       console.log("Download initiated")
//     } catch (error) {
//       console.error("Error creating download:", error)
//       setError("Error creating download file")
//     }
//   }

//   // Show debug info in UI
//   const debugInfo = (
//     <div className="mt-4 p-4 bg-gray-100 rounded text-xs">
//       <div><strong>Debug Info:</strong></div>
//       <div>Results: {results ? `Array with ${results.length} items` : 'null'}</div>
//       <div>Results type: {typeof results}</div>
//       <div>Is processing: {isProcessing.toString()}</div>
//       <div>Error: {error || 'none'}</div>
//       <div>File: {uploadedFile?.name || 'none'}</div>
//       <div>Model: {selectedModel || 'none'}</div>
//     </div>
//   )

//   return (
//     <div className="min-h-screen bg-gradient-to-br from-blue-50 to-indigo-100">
//       <Header />
//       <div className="w-full px-8 py-8 pt-20">
//         <div className="grid grid-cols-1 lg:grid-cols-4 gap-8">
//           {/* Input Panel */}
//           <div className="lg:col-span-1">
//             <Card className="h-fit">
//               <CardHeader>
//                 <CardTitle className="flex items-center gap-2">
//                   <Upload className="h-5 w-5" />
//                   Input
//                 </CardTitle>
//               </CardHeader>
//               <CardContent className="space-y-6">
//                 {/* Method Selection - Now at the top */}
//                 <div>
//                   <div className="flex items-center gap-2 mb-1">
//                     <Label htmlFor="model">Select method</Label>
//                     <TooltipProvider>
//                       <Tooltip>
//                         <TooltipTrigger asChild>
//                           <Button variant="outline" className="p-1 h-auto rounded-full">
//                             <Info className="h-3 w-3" />
//                           </Button>
//                         </TooltipTrigger>
//                         <TooltipContent side="bottom" className="w-64 p-2 text-center">
//                           <p><b>Knowledge based approach:</b> rules are designed from experimental outcomes gives likelihood score of nitrosamination for given Nitrogen center</p>
//                           <p><b>GAT model:</b> Graph Attention Network based ML model trained over experimental data</p>
//                         </TooltipContent>
//                       </Tooltip>
//                     </TooltipProvider>
//                   </div>
//                   <Select value={selectedModel} onValueChange={handleModelChange}>
//                     <SelectTrigger className="mt-1">
//                       <SelectValue placeholder="Choose processing method" />
//                     </SelectTrigger>
//                     <SelectContent>
//                       <SelectItem value="rule-based">
//                         <div className="flex items-center gap-2">
//                           Knowledge-based                         
//                         </div>
//                       </SelectItem>
//                       <SelectItem value="gat">
//                         <div className="flex items-center gap-2">
//                           GAT (Graph Attention)
//                         </div>
//                       </SelectItem>
//                     </SelectContent>
//                   </Select>
//                 </div>

//                 {/* Only show tabs if method is selected */}
//                 <Tabs value={activeTab} onValueChange={handleTabChange} className="w-full">
//                     <TabsList className="grid w-full grid-cols-2">
//                       <TabsTrigger value="single-smiles">Single SMILES</TabsTrigger>
//                       <TabsTrigger value="file-upload">Multiple SMILES</TabsTrigger>
//                     </TabsList>

//                     <TabsContent value="single-smiles" className="space-y-4">
//                       <div>
//                         <Label htmlFor="name">Name</Label>
//                         <Input 
//                           id="name" 
//                           placeholder="Enter compound name" 
//                           className="mt-1"
//                           value={singleName}
//                           onChange={(e) => setSingleName(e.target.value)}
//                         />
//                       </div>
                      
//                       <div>
//                         <Label htmlFor="smiles">SMILES</Label>
//                         <Input 
//                           id="smiles" 
//                           placeholder="Enter SMILES string" 
//                           className="mt-1"
//                           value={singleSmiles}
//                           onChange={(e) => setSingleSmiles(e.target.value)}
//                         />
//                       </div>

//                       {/* Show pKa field only for rule-based method */}
//                       {selectedModel === "rule-based" && (
//                         <div>
//                           <Label htmlFor="pka">pKa at 25 °C</Label>
//                           <Input 
//                             id="pka" 
//                             placeholder="Enter pKa value" 
//                             className="mt-1"
//                             value={singlePka}
//                             onChange={(e) => setSinglePka(e.target.value)}
//                           />
//                         </div>
//                       )}
//                     </TabsContent>

//                     <TabsContent value="file-upload" className="space-y-4">
//                       <FileUpload onFileUpload={handleFileUpload} selectedModel={selectedModel} />
//                       {uploadedFile && (
//                         <div className="text-sm text-green-600">✓ File uploaded: {uploadedFile.name}</div>
//                       )}
//                     </TabsContent>
//                   </Tabs>

//                 {error && (
//                   <Alert variant="destructive">
//                     <AlertDescription>{error}</AlertDescription>
//                   </Alert>
//                 )}

//                 <Button
//                     onClick={handleProcess}
//                     disabled={isProcessing || 
//                       (activeTab === "file-upload" && !uploadedFile) ||
//                       (activeTab === "single-smiles" && !validateSingleInputs())
//                     }
//                     className="w-full"
//                   >
//                     {isProcessing ? (
//                       <>
//                         <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-white mr-2" />
//                         Processing...
//                       </>
//                     ) : (
//                       <>
//                         <Play className="h-4 w-4 mr-2" />
//                         Submit
//                       </>
//                     )}
//                   </Button>
//               </CardContent>
//             </Card>
//           </div>

//           {/* Results Panel */}
//           <div className="lg:col-span-3">
//             <Card className="h-fit">
//               <CardHeader>
//                 <CardTitle>Results</CardTitle>
//               </CardHeader>
//               <CardContent className="min-h-[600px]">
//                 {results && Array.isArray(results) && results.length > 0 ? (
//                   <DataTable data={results} resultType={selectedModel as 'rule-based' | 'gat' } />
//                 ) : (
//                   <div className="flex items-center justify-center h-64 text-gray-500">
//                     <div className="text-center">
//                       <Info className="h-12 w-12 mx-auto mb-4 opacity-50" />
//                       <p>
//                         {!selectedModel 
//                           ? "Select a method to get started"
//                           : "Upload a CSV file or enter single SMILES data to see results"
//                         }
//                       </p>
//                       {isProcessing && (
//                         <div className="mt-4">
//                           <div className="animate-spin rounded-full h-8 w-8 border-b-2 border-blue-500 mx-auto"></div>
//                           <p className="mt-2 text-sm">Processing your data...</p>
//                         </div>
//                       )}
//                     </div>
//                   </div>
//                 )}
//               </CardContent>
//             </Card>
//           </div>
//         </div>

//         {/* About Section */}
//         <Card className="mt-8">
//           {/* Keep your existing about section content */}
//         </Card>
//       </div>
//     </div>
//   )
// }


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
import { Badge } from "@/components/ui/badge"
import { DataTable } from "@/components/data-table"

import { Tooltip, TooltipContent, TooltipProvider, TooltipTrigger } from "@/components/ui/tooltip"
import { FileUpload } from "@/components/file-upload"
import Header from "@/components/header"
import Papa from "papaparse"

export default function ChemicalPipelinePage() {
  const [selectedModel, setSelectedModel] = useState<string>("rule-based")
  const [uploadedFile, setUploadedFile] = useState<File | null>(null)
  const [singleSmiles, setSingleSmiles] = useState<string>("")
  const [singleName, setSingleName] = useState<string>("")
  const [singlePka, setSinglePka] = useState<string>("")
  const [activeTab, setActiveTab] = useState<string>("single-smiles")
  const [isProcessing, setIsProcessing] = useState(false)
  const [results, setResults] = useState<any[] | null>(null)
  const [error, setError] = useState<string>("")
  const [isClient, setIsClient] = useState(false)

  // Set isClient to true when component mounts
  useEffect(() => {
    setIsClient(true)
  }, [])

  // Debug results whenever they change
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

  const handleFileUpload = (file: File) => {
    setUploadedFile(file)
    setError("")
    setResults(null)
    console.log("File uploaded:", file.name)
  }

  const handleTabChange = (value: string) => {
    setActiveTab(value)
    setError("")
    setResults(null)
    
    // Clear inputs when switching tabs
    if (value === "single-smiles") {
      setUploadedFile(null) // Clear file when switching to single SMILES
    } else if (value === "file-upload") {
      setSingleSmiles("") // Clear SMILES input when switching to file upload
      setSingleName("")
      setSinglePka("")
    }
    
    console.log("Tab switched to:", value)
  }

  const handleModelChange = (value: string) => {
    setSelectedModel(value)
    // Clear all inputs when model changes
    setSingleSmiles("")
    setSingleName("")
    setSinglePka("")
    setUploadedFile(null)
    setError("")
    setResults(null)
  }

  const validateSingleInputs = () => {
    if (selectedModel === "rule-based") {
      return singleName.trim() && singleSmiles.trim() && singlePka.trim()
    } else if (selectedModel === "gat") {
      return singleName.trim() && singleSmiles.trim()
    }
    return false
  }

  const handleProcess = async () => {
    // Validate inputs based on active tab
    if (activeTab === "file-upload" && (!uploadedFile || !selectedModel)) {
      setError("Please select a file and model before processing.")
      return
    }
    
    if (activeTab === "single-smiles" && (!validateSingleInputs() || !selectedModel)) {
      const requiredFields = selectedModel === "rule-based" 
        ? "name, SMILES string, and pKa value" 
        : "name and SMILES string"
      setError(`Please enter ${requiredFields} and select a model before processing.`)
      return
    }

    console.log("=== STARTING PROCESS ===")
    console.log("Active tab:", activeTab)
    console.log("File:", uploadedFile?.name)
    console.log("SMILES:", singleSmiles)
    console.log("Name:", singleName)
    console.log("pKa:", singlePka)
    console.log("Model:", selectedModel)

    setIsProcessing(true)
    setError("")
    setResults(null)

    try {
      const formData = new FormData()
      
      if (activeTab === "file-upload") {
        formData.append("file", uploadedFile!)
        console.log("Sending file:", uploadedFile!.name)
      } else {
        // For single SMILES, create a temporary CSV-like data
        let csvData = ""
        if (selectedModel === "rule-based") {
          // csvData = "Name,SMILES,pKa at 25 °C\n" + `"${singleName}","${singleSmiles}","${singlePka}"`
          csvData = "Name,SMILES,pKa_25\n" + `"${singleName}","${singleSmiles}","${singlePka}"`
        } else {
          csvData = "Name,SMILES\n" + `"${singleName}","${singleSmiles}"`
        }
        console.log("Generated CSV data:", csvData)
        const blob = new Blob([csvData], { type: "text/csv" })
        formData.append("file", blob, "input_data.csv")
        console.log("Sending single SMILES as CSV blob")
      }
      
      formData.append("model", selectedModel)

      console.log("Sending request to /api/process")
      
      const response = await fetch("/api/process", {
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
      
      if (result.data && Array.isArray(result.data) && result.data.length > 0) {
        console.log("First data item:", result.data[0])
        console.log("First data item keys:", Object.keys(result.data[0] || {}))
      }
      console.log("===================")

      if (!response.ok) {
        throw new Error(result.error || `HTTP error! status: ${response.status}`)
      }

      if (result.success && result.data) {
        // A more robust function to parse numeric strings into numbers
        const parseNumerics = (data: any[]) => {
          return data.map(row => {
            const newRow: { [key: string]: any } = {};
            for (const key in row) {
              const value = row[key];
              // Skip parsing for columns that are expected to contain HTML
              if (key.toLowerCase().includes('amine') || key.toLowerCase().includes('structure') || key.toLowerCase().includes('smile')) {
                newRow[key] = value;
              } else if (typeof value === 'string' && !isNaN(parseFloat(value)) && isFinite(value as any)) {
                newRow[key] = parseFloat(value);
              } else {
                newRow[key] = value;
              }
            }
            return newRow;
          });
        };
        
        const parsedData = parseNumerics(result.data);
        setResults(parsedData);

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
      a.download = "processed_results.csv"
      a.click()
      URL.revokeObjectURL(url)
      console.log("Download initiated")
    } catch (error) {
      console.error("Error creating download:", error)
      setError("Error creating download file")
    }
  }

  // Show debug info in UI
  const debugInfo = (
    <div className="mt-4 p-4 bg-gray-100 rounded text-xs">
      <div><strong>Debug Info:</strong></div>
      <div>Results: {results ? `Array with ${results.length} items` : 'null'}</div>
      <div>Results type: {typeof results}</div>
      <div>Is processing: {isProcessing.toString()}</div>
      <div>Error: {error || 'none'}</div>
      <div>File: {uploadedFile?.name || 'none'}</div>
      <div>Model: {selectedModel || 'none'}</div>
    </div>
  )

  return (
    <div className="min-h-screen bg-gradient-to-br from-blue-50 to-indigo-100">
      <Header />
      <div className="w-full px-8 py-8 pt-20">
        <div className="grid grid-cols-1 lg:grid-cols-4 gap-8">
          {/* Input Panel */}
          <div className="lg:col-span-1">
            <Card className="h-fit">
              <CardHeader>
                <CardTitle className="flex items-center gap-2">
                  <Upload className="h-5 w-5" />
                  Input
                </CardTitle>
              </CardHeader>
              <CardContent className="space-y-6">
                {/* Method Selection - Now at the top */}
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
                        <TooltipContent side="bottom" className="w-70 p-2 text-center">
                          <p><b>Knowledge based approach:</b> A cheminformatics-based method that assigns scores to predefined rules, with the final score determining the likelihood of a nitrogen atom being nitrosatable.</p>
                          <p><b>GAT model:</b> This model uses a Graph Attention Network (GAT) to predict whether nitrogen atoms in a molecule (given as SMILES input) are nitrosatable. It outputs node-level predictions with confidence scores for each nitrogen.</p>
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

                {/* Only show tabs if method is selected */}
                <Tabs value={activeTab} onValueChange={handleTabChange} className="w-full">
                    <TabsList className="grid w-full grid-cols-2">
                      <TabsTrigger value="single-smiles">Single SMILES</TabsTrigger>
                      <TabsTrigger value="file-upload">Multiple SMILES</TabsTrigger>
                    </TabsList>

                    <TabsContent value="single-smiles" className="space-y-4">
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

                      {/* Show pKa field only for rule-based method */}
                      {selectedModel === "rule-based" && (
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
                      {uploadedFile && (
                        <div className="text-sm text-green-600">✓ File uploaded: {uploadedFile.name}</div>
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
                      (activeTab === "file-upload" && !uploadedFile) ||
                      (activeTab === "single-smiles" && !validateSingleInputs())
                    }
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
                        Submit
                      </>
                    )}
                  </Button>
              </CardContent>
            </Card>
          </div>

          {/* Results Panel */}
          <div className="lg:col-span-3">
            <Card className="h-fit">
              <CardHeader>
                {/* <CardTitle>Results</CardTitle> */}
              </CardHeader>
              <CardContent className="min-h-[600px]">
                {results && Array.isArray(results) && results.length > 0 ? (
                  <DataTable data={results} resultType={selectedModel as 'rule-based' | 'gat' } />
                ) : (
                  <div className="flex items-center justify-center h-64 text-gray-500">
                    <div className="text-center">
                      <Info className="h-12 w-12 mx-auto mb-4 opacity-50" />
                      <p>
                        {!selectedModel 
                          ? "Select a method to get started"
                          : "Upload a CSV file or enter single SMILES data to see results"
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

        {/* About Section */}
        <Card className="mt-8">
          {/* Keep your existing about section content */}
        </Card>
      </div>
    </div>
  )
}