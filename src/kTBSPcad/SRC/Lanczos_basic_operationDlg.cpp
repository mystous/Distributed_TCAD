
// Lanczos_basic_operationDlg.cpp : implementation file
//

#include "stdafx.h"
#include "Lanczos_basic_operation.h"
#include "Lanczos_basic_operationDlg.h"
#include "afxdialogex.h"

#include "Utility.h"
#include "LanczosLaunching.h"
#include <algorithm>
#include "Global.h"
#include "TBMS_Solver.h"

#include "mkl.h"

#ifdef _DEBUG
#define new DEBUG_NEW
#endif


// CAboutDlg dialog used for App About

class CAboutDlg : public CDialogEx
{
public:
	CAboutDlg();

// Dialog Data
	enum { IDD = IDD_ABOUTBOX };

	protected:
	virtual void DoDataExchange(CDataExchange* pDX);    // DDX/DDV support

// Implementation
protected:
	DECLARE_MESSAGE_MAP()
};

CAboutDlg::CAboutDlg() : CDialogEx(CAboutDlg::IDD)
{
}

void CAboutDlg::DoDataExchange(CDataExchange* pDX)
{
	CDialogEx::DoDataExchange(pDX);
}

BEGIN_MESSAGE_MAP(CAboutDlg, CDialogEx)
END_MESSAGE_MAP()


// CLanczos_basic_operationDlg dialog



CLanczos_basic_operationDlg::CLanczos_basic_operationDlg(CWnd* pParent /*=NULL*/)
	: CDialogEx(CLanczos_basic_operationDlg::IDD, pParent)
{
	m_hIcon = AfxGetApp()->LoadIcon(IDR_MAINFRAME);
}

void CLanczos_basic_operationDlg::DoDataExchange(CDataExchange* pDX)
{
	CDialogEx::DoDataExchange(pDX);
	DDX_Control(pDX, IDC_LIST_MSG, m_listMsg);
}

BEGIN_MESSAGE_MAP(CLanczos_basic_operationDlg, CDialogEx)
	ON_WM_SYSCOMMAND()
	ON_WM_PAINT()
	ON_WM_QUERYDRAGICON()
	ON_BN_CLICKED(IDC_BUTTON_BUILD_CSR, &CLanczos_basic_operationDlg::OnBnClickedButtonBuildCsr)
	ON_BN_CLICKED(IDC_BUTTON_LANCZOS_ITERATION, &CLanczos_basic_operationDlg::OnBnClickedButtonLanczosIteration)
	ON_BN_CLICKED(IDC_BUTTON_MKL_TEST, &CLanczos_basic_operationDlg::OnBnClickedButtonMklTest)
	ON_BN_CLICKED(IDC_BUTTON_LANCZOS_ITERATION_2000, &CLanczos_basic_operationDlg::OnBnClickedButtonLanczosIteration2000)
	ON_BN_CLICKED(IDC_BUTTON_COMPARE_MATLAB_SEORTH, &CLanczos_basic_operationDlg::OnBnClickedButtonCompareMatlabSeorth)
	ON_BN_CLICKED(IDC_BUTTON_MAKE_SAMPLE, &CLanczos_basic_operationDlg::OnBnClickedButtonMakeSample)
	ON_BN_CLICKED(IDC_BUTTON_COMPARE_MATLAB_SEORTH_STOP, &CLanczos_basic_operationDlg::OnBnClickedButtonCompareMatlabSeorthStop)
	ON_BN_CLICKED(IDC_BUTTON_COMPARE_MATLAB_MPI, &CLanczos_basic_operationDlg::OnBnClickedButtonCompareMatlabMpi)
	ON_BN_CLICKED(IDC_BUTTON_CONVERT_MATRIX, &CLanczos_basic_operationDlg::OnBnClickedButtonConvertMatrix)
	ON_BN_CLICKED(IDC_BUTTON_LARGE_HAMLI, &CLanczos_basic_operationDlg::OnBnClickedButtonLargeHamli)
	ON_BN_CLICKED(IDC_BUTTON_TEST_NORMAL, &CLanczos_basic_operationDlg::OnBnClickedButtonTestNormal)
END_MESSAGE_MAP()


// CLanczos_basic_operationDlg message handlers

BOOL CLanczos_basic_operationDlg::OnInitDialog()
{
	CDialogEx::OnInitDialog();

	// Add "About..." menu item to system menu.

	// IDM_ABOUTBOX must be in the system command range.
	ASSERT((IDM_ABOUTBOX & 0xFFF0) == IDM_ABOUTBOX);
	ASSERT(IDM_ABOUTBOX < 0xF000);

	CMenu* pSysMenu = GetSystemMenu(FALSE);
	if (pSysMenu != NULL)
	{
		BOOL bNameValid;
		CString strAboutMenu;
		bNameValid = strAboutMenu.LoadString(IDS_ABOUTBOX);
		ASSERT(bNameValid);
		if (!strAboutMenu.IsEmpty())
		{
			pSysMenu->AppendMenu(MF_SEPARATOR);
			pSysMenu->AppendMenu(MF_STRING, IDM_ABOUTBOX, strAboutMenu);
		}
	}

	// Set the icon for this dialog.  The framework does this automatically
	//  when the application's main window is not a dialog
	SetIcon(m_hIcon, TRUE);			// Set big icon
	SetIcon(m_hIcon, FALSE);		// Set small icon

	// TODO: Add extra initialization here

	/*CEdit	*pIteration = (CEdit*)GetDlgItem(IDC_EDIT_ITERATION);
	if (NULL != pIteration)
		pIteration->SetWindowTextW(L"2000");

	CEdit	*pInterval = (CEdit*)GetDlgItem(IDC_EDIT_CHECK_INTERVAL);
	if (NULL != pInterval)
		pInterval->SetWindowTextW(L"100");

	CEdit	*pEgvCount = (CEdit*)GetDlgItem(IDC_EDIT_EIGV_COUNT);
	if (NULL != pEgvCount)
		pEgvCount->SetWindowTextW(L"10");

	CButton	*pSelect = (CButton*)GetDlgItem(IDC_CHECK_SELECT_ORTH);
	if (NULL != pSelect)
		pSelect->SetCheck(BST_UNCHECKED);

	CButton	*pCalcuVect = (CButton*)GetDlgItem(IDC_CHECK_CALCU_VECTOR);
	if (NULL != pCalcuVect)
		pCalcuVect->SetCheck(BST_CHECKED);
		*/

	DWORD dwType = REG_SZ;
	DWORD dwSize = 128;
	HKEY hKey;
	LONG lResult;
	TCHAR szBuffer[128];

	lResult = RegOpenKeyEx(HKEY_CURRENT_USER, L"SOFTWARE\\Lanczos_Solver", 0, KEY_READ, &hKey);
	if (lResult == ERROR_SUCCESS)
		RegQueryValueEx(hKey, L"Range", NULL, &dwType, (LPBYTE)szBuffer, &dwSize);
	
	CEdit			*pEdit = (CEdit*)GetDlgItem(IDC_EDIT_TEST_RANGE);

	if (NULL != pEdit)
		pEdit->SetWindowTextW(szBuffer);

	return TRUE;  // return TRUE  unless you set the focus to a control
}

void CLanczos_basic_operationDlg::OnSysCommand(UINT nID, LPARAM lParam)
{
	if ((nID & 0xFFF0) == IDM_ABOUTBOX)
	{
		CAboutDlg dlgAbout;
		dlgAbout.DoModal();
	}
	else
	{
		CDialogEx::OnSysCommand(nID, lParam);
	}
}

// If you add a minimize button to your dialog, you will need the code below
//  to draw the icon.  For MFC applications using the document/view model,
//  this is automatically done for you by the framework.

void CLanczos_basic_operationDlg::OnPaint()
{
	if (IsIconic())
	{
		CPaintDC dc(this); // device context for painting

		SendMessage(WM_ICONERASEBKGND, reinterpret_cast<WPARAM>(dc.GetSafeHdc()), 0);

		// Center icon in client rectangle
		int cxIcon = GetSystemMetrics(SM_CXICON);
		int cyIcon = GetSystemMetrics(SM_CYICON);
		CRect rect;
		GetClientRect(&rect);
		int x = (rect.Width() - cxIcon + 1) / 2;
		int y = (rect.Height() - cyIcon + 1) / 2;

		// Draw the icon
		dc.DrawIcon(x, y, m_hIcon);
	}
	else
	{
		CDialogEx::OnPaint();
	}
}

// The system calls this function to obtain the cursor to display while the user drags
//  the minimized window.
HCURSOR CLanczos_basic_operationDlg::OnQueryDragIcon()
{
	return static_cast<HCURSOR>(m_hIcon);
}






void CLanczos_basic_operationDlg::OnBnClickedButtonBuildCsr()
{
	// TODO: Add your control notification handler code here
	CWaitCursor cur;
	
	CUtility::SetShow(true);
	//CKNLanczosTest::TestCSRBuilding();
	AfxMessageBox(TEXT("CSR Test Over!"));
}


void CLanczos_basic_operationDlg::OnBnClickedButtonLanczosIteration()
{
	// TODO: Add your control notification handler code here
	CWaitCursor cur;

	//CKNLanczosTest::TestSimpleLanczos();
	AfxMessageBox(TEXT("Lanczos Test Over!"));
}


void CLanczos_basic_operationDlg::OnBnClickedButtonMklTest()
{
	double *A, *B, *C;
	int m, n, k, i, j;
	double alpha, beta;

	TRACE("\n This example computes real matrix C=alpha*A*B+beta*C using \n"
		" Intel¢ç MKL function dgemm, where A, B, and  C are matrices and \n"
		" alpha and beta are double precision scalars\n\n");

	m = 2000, k = 200, n = 1000;
	TRACE(" Initializing data for matrix multiplication C=A*B for matrix \n"
		" A(%ix%i) and matrix B(%ix%i)\n\n", m, k, k, n);
	alpha = 1.0; beta = 0.0;

	TRACE(" Allocating memory for matrices aligned on 64-byte boundary for better \n"
		" performance \n\n");
	A = (double *)mkl_malloc(m*k*sizeof(double), 64);
	B = (double *)mkl_malloc(k*n*sizeof(double), 64);
	C = (double *)mkl_malloc(m*n*sizeof(double), 64);
	if (A == NULL || B == NULL || C == NULL) {
		TRACE("\n ERROR: Can't allocate memory for matrices. Aborting... \n\n");
		mkl_free(A);
		mkl_free(B);
		mkl_free(C);
		return;
	}

	TRACE(" Intializing matrix data \n\n");
	for (i = 0; i < (m*k); i++) {
		A[i] = (double)(i + 1);
	}

	for (i = 0; i < (k*n); i++) {
		B[i] = (double)(-i - 1);
	}

	for (i = 0; i < (m*n); i++) {
		C[i] = 0.0;
	}

	TRACE(" Computing matrix product using Intel¢ç MKL dgemm function via CBLAS interface \n\n");
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
		m, n, k, alpha, A, k, B, n, beta, C, n);
	TRACE("\n Computations completed.\n\n");

	TRACE(" Top left corner of matrix A: \n");
	for (i = 0; i<min(m, 6); i++) {
		for (j = 0; j<min(k, 6); j++) {
			TRACE("%12.0f\n", A[j + i*k]);
		}
		TRACE("\n");
	}

	TRACE("\n Top left corner of matrix B: \n");
	for (i = 0; i<min(k, 6); i++) {
		for (j = 0; j<min(n, 6); j++) {
			TRACE("%12.0f\n", B[j + i*n]);
		}
		TRACE("\n");
	}

	TRACE("\n Top left corner of matrix C: \n");
	for (i = 0; i<min(m, 6); i++) {
		for (j = 0; j<min(n, 6); j++) {
			TRACE("%12.5G\n", C[j + i*n]);
		}
		TRACE("\n");
	}

	TRACE("\n Deallocating memory \n\n");
	mkl_free(A);
	mkl_free(B);
	mkl_free(C);

	TRACE(" Example completed. \n\n");



	//LAPACKE_ssteqr(20, 'I', )
	//dsyevx()


	return;
}


void CLanczos_basic_operationDlg::GetParam(int &nIteration, int &nInterval, int &nEigCount, bool &bSelect, bool &bCalcuVector)
{
	CString			strTemp;

	CEdit	*pEgvCount = (CEdit*)GetDlgItem(IDC_EDIT_EIGV_COUNT);
	if (NULL != pEgvCount)
		pEgvCount->GetWindowTextW(strTemp);
	nEigCount = _wtoi(strTemp.GetBuffer());
	strTemp.ReleaseBuffer();

	CEdit	*pIteration = (CEdit*)GetDlgItem(IDC_EDIT_ITERATION);
	if (NULL != pIteration)
		pIteration->GetWindowTextW(strTemp);
	nIteration = _wtoi(strTemp.GetBuffer());
	strTemp.ReleaseBuffer();

	CEdit	*pInterval = (CEdit*)GetDlgItem(IDC_EDIT_CHECK_INTERVAL);
	if (NULL != pInterval)
		pInterval->GetWindowTextW(strTemp);
	nInterval = _wtoi(strTemp.GetBuffer());
	strTemp.ReleaseBuffer();

	int nStatus;
	CButton	*pSelect = (CButton*)GetDlgItem(IDC_CHECK_SELECT_ORTH);
	if (NULL != pSelect)
		nStatus = pSelect->GetCheck();

	if (BST_CHECKED == nStatus)
		bSelect = true;
	else
		bSelect = false;

	pSelect = (CButton*)GetDlgItem(IDC_CHECK_CALCU_VECTOR);
	if (NULL != pSelect)
		nStatus = pSelect->GetCheck();

	if (BST_CHECKED == nStatus)
		bCalcuVector = true;
	else
		bCalcuVector = false;
}

void CLanczos_basic_operationDlg::OnBnClickedButtonLanczosIteration2000()
{
	// TODO: Add your control notification handler code here

	CWaitCursor cur;
	
	int nIteration, nInterval, nEigCount;
	bool bSelect, bCalcuVector;

	CUtility::SetShow(true);

	GetParam(nIteration, nInterval, nEigCount, bSelect, bCalcuVector);
	//CKNLanczosTest::TestLanczos(nIteration, nInterval, nEigCount, bCalcuVector);
	AfxMessageBox(TEXT("Lanczos Test Over!"));
}


void CLanczos_basic_operationDlg::OnBnClickedButtonCompareMatlabSeorth()
{
	// TODO: Add your control notification handler code here
	CWaitCursor cur;

	int nIteration, nInterval, nEigCount;
	bool bSelect, bCalcuVector;

	GetParam(nIteration, nInterval, nEigCount, bSelect, bCalcuVector);
	CUtility::SetShow(true);

	//CKNLanczosTest::CompareWithMatLabSeOrth_(nIteration, nInterval, nEigCount, bSelect, bCalcuVector);

	/*CKNLanczosTest::CompareWithMatLabSeOrth(nIteration, nInterval, nEigCount, bSelect);
	AfxMessageBox(TEXT("Lanczos Test Over!"));*/
}

void CLanczos_basic_operationDlg::OnBnClickedButtonCompareMatlabSeorthStop()
{
	// TODO: Add your control notification handler code here
	//CKNLanczosTest::StopLanczos();
}



void CLanczos_basic_operationDlg::OnBnClickedButtonMakeSample()
{
	// TODO: Add your control notification handler code here

	char		szBuffer[1024];
	FILE		*fpMatlabAnswer = NULL;
	int			nMatlabAnswerCount = 0;
	int			nReadIndex = 0;
	int			i;
	int			nIndex;
	int			nFindEigenValue = 60;
	FILE		*fpMatlabResult = NULL;


	for (nIndex = 1; nIndex <= 41; nIndex++)
	{
		double		*pMatlabAnswer = (double*)malloc(sizeof(double)* nFindEigenValue);

		if (NULL == pMatlabAnswer)
			continue;

		nMatlabAnswerCount = 0;
		sprintf(szBuffer, "data\\Matlab_result_%d_%d.dat", nFindEigenValue, nIndex);
		if (NULL != (fpMatlabAnswer = fopen(szBuffer, "rb")))
		{
			double		temp;
			while (0 != fread(&temp, sizeof(double), 1, fpMatlabAnswer))
			{
				if (temp >= 1.2 && temp <= 2.3)
					pMatlabAnswer[nMatlabAnswerCount++] = temp;
			}
			fclose(fpMatlabAnswer);
		}

		char		szBuffer[1000000]  = "";
		if (NULL != (fpMatlabResult=fopen("data\\Matlabresult.csv", "at")))
		{
			for (i = 0; i < nMatlabAnswerCount; i++)
			{
				sprintf(szBuffer, "%s,%20.20f", szBuffer, pMatlabAnswer[i]);
			}

			strcat(szBuffer, "\n");
			fputs(szBuffer, fpMatlabResult);
			fclose(fpMatlabResult);
		}

		free(pMatlabAnswer);
		pMatlabAnswer = NULL;
	}
}

void CLanczos_basic_operationDlg::OnBnClickedButtonCompareMatlabMpi()
{
}

void CLanczos_basic_operationDlg::OnBnClickedButtonConvertMatrix()
{
	// TODO: Add your control notification handler code here
	CWaitCursor			wait;
	CStdioFile			file;
	std::vector<double>		vectRow, vectCol, vectReal, vectImag;
	int						nCount = 0;


	if (file.Open(L"D:\\prj_data\\Hamiltonian", CFile::modeRead))
	{
		CString				strTemp;
		double				fRow, fCol, fReal, fImage;
		CFile				fileWrite;

		if (fileWrite.Open(L"D:\\prj_data\\Hamiltonian.dat", CFile::modeCreate | CFile::modeWrite))
		{


			while (file.ReadString(strTemp))
			{
				nCount++;
				int		curPos = 0;

				CString strToken = strTemp.Tokenize(L"   ", curPos);

				fRow = _wtof(strToken.GetBuffer());
				strToken.ReleaseBuffer();

				fileWrite.Write(&fRow, sizeof(double));

				strToken = strTemp.Tokenize(L"   ", curPos);
				fCol = _wtof(strToken.GetBuffer());
				strToken.ReleaseBuffer();

				fileWrite.Write(&fCol, sizeof(double));

				strToken = strTemp.Tokenize(L"   ", curPos);
				fReal = _wtof(strToken.GetBuffer());
				strToken.ReleaseBuffer();

				fileWrite.Write(&fReal, sizeof(double));

				strToken = strTemp.Tokenize(L"   ", curPos);
				fImage = _wtof(strToken.GetBuffer());
				strToken.ReleaseBuffer();

				fileWrite.Write(&fImage, sizeof(double));
			}
			fileWrite.Close();
		}

		file.Close();
	}

	CString		strMsg;

	strMsg.Format(L"%d", nCount);
	OutputDebugString(strMsg);

	AfxMessageBox(strMsg);
}


void CLanczos_basic_operationDlg::OnBnClickedButtonLargeHamli()
{
	CWaitCursor cur;

	/*CUtility::SetShow(true);
	CKNGeometricShape			GeometricShape;
	CKNMatrixOperation::CKNCSR	*pResult = NULL;
	CCommandFileParser::LPINPUT_CMD_PARAM lpParam;*/

	///< Matlab compare 2,000 by 2,000
	//CLanczosLaunching::LaunchingLanczos("D:\\git\\data\\input_matlab_compare.cmd", "D:\\git\\data\\Matlab_1_.dat"); 

	///< Largefile 393,040 by 393,040
	//CUtility::SetShow(true);
	//CLanczosLaunching::LaunchingLanczos("D:\\git\\data\\input_393040.cmd", "D:\\git\\data\\Hamiltonian_sort_393040_.dat");
	
	///< Extream large file 1,105,920 by 1,105,920
	//CLanczosLaunching::LaunchingLanczos("D:\\git\\data\\TB_hamiltonian_0.dat", "D:\\git\\data\\input_extream.cmd");
	
	/*pResult = CKNGeometricConstructionLaunch::LaunchingGeometricConstruction("D:\\git\\data\\input_393040.cmd", &GeometricShape, &lpParam, true);
	CLanczosLaunching::LaunchingLanczos(pResult, lpParam);
	FREE_MEM(lpParam);
	CKNMatrixOperation::FreeCSR(pResult);*/

	CTBMS_Solver::Launching_TBMS_Solver("D:\\git\\data\\input_ipcc.cmd", false, true);
	//CTBMS_Solver::Launching_TBMS_Solver("D:\\git_vp\\ipcc\\testcase\\tc_025.tc", false, true);
}


void CLanczos_basic_operationDlg::OnBnClickedButtonTestNormal()
{
	// TODO: Add your control notification handler code here

	CEdit			*pEdit = (CEdit*)GetDlgItem(IDC_EDIT_TEST_RANGE);
	int				i;
	CWaitCursor		cur;

	m_arrayTestList.RemoveAll();

	if (NULL != pEdit)
	{
		CString			strRange;
		CString			resToken;
		int				curPos = 0;
		CRegKey			RegKey;

		pEdit->GetWindowTextW(strRange);

		RegKey.Create(HKEY_CURRENT_USER, L"SOFTWARE\\Lanczos_Solver");
		RegKey.SetStringValue(L"Range", strRange);
		RegKey.Close();

		resToken = strRange.Tokenize(L",", curPos);

		while (resToken != L"")
		{
			if (-1 != resToken.Find(L"-"))
			{
				CString		strSubRange, resToken2;
				int			curPos2 = 0;
				int			nStart = -1, nEnd = -1;

				strSubRange = resToken;

				resToken2 = strSubRange.Tokenize(L"-", curPos2);
				while (resToken2 != L"")
				{
					if (-1 == nStart)
					{
						nStart = _wtoi(resToken2.GetBuffer());
						resToken2.ReleaseBuffer();
					}
					else
					{
						nEnd = _wtoi(resToken2.GetBuffer());
						resToken2.ReleaseBuffer();
					}
					resToken2 = strSubRange.Tokenize(L"-", curPos2);
				}

				if (-1 != nStart && -1 != nEnd)
				{
					for (i = nStart; i < nEnd + 1; i++)
						m_arrayTestList.Add(i);
				}
			}
			else
			{
				m_arrayTestList.Add(_wtoi(resToken.GetBuffer()));
				resToken.ReleaseBuffer();
			}
			resToken = strRange.Tokenize(L",", curPos);
		}

		
	}

	

	for (i = 0; i < m_arrayTestList.GetSize(); i++)
	{
		CString		strMsg, strPath;

		strMsg.Format(L"tc_%03d.tc is testing...", m_arrayTestList.GetAt(i));
		AddMsg(strMsg);

		strPath.Format(L"..\\..\\testcase\\tc_%03d.tc", m_arrayTestList.GetAt(i));

		USES_CONVERSION;
		CTBMS_Solver::Launching_TBMS_Solver(W2A(strPath), false, true, false);
	}

}

void CLanczos_basic_operationDlg::AddMsg(CString strMsg)
{
	int				nIndex = m_listMsg.InsertString(-1, strMsg);
	m_listMsg.SetCurSel(nIndex);
}
